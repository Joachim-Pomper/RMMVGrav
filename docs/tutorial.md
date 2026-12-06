# Tutorial: a first calculation

This tutorial computes the anomaly-induced stress-energy tensor around a Schwarzschild black hole
and checks it. It takes about a minute to run. Type the commands into a Jupyter notebook with
the SageMath kernel, or into a `sage` session; the code uses Sage syntax such as
`X.<t,r,th,ph> = ...`. If you are unsure about the physics, read {doc}`theory` first.

## 1. The spacetime

```python
from rmvgrav import *
from rmvgrav.exact_solutions import phi_ss_i

M = Manifold(4, 'M', latex_name=r'\mathcal{M}', structure='Lorentzian')
X.<t,r,th,ph> = M.chart(r"t r:(0,+oo) th:(0,pi):\theta ph:(0,2*pi):\phi")

r_s = var('r_s')
assume(r_s > 0); assume(r > r_s)       # exterior region, helps simplification

g = M.metric(name='g')
g[0,0] = -(1 - r_s/r)
g[1,1] = 1/(1 - r_s/r)
g[2,2] = r^2
g[3,3] = r^2*sin(th)^2
```

## 2. Geometry and curvature invariants

`calculateGeometricStruct` computes the connection and curvature once; everything else reuses them.

```python
geom = calculateGeometricStruct(g)     # prints a progress bar
sorted(geom)
```
```text
['C', 'R', 'Ric', 'g', 'nabla']
```

```python
cinva = calculateInvariants(geom)
cinva["CC"].expr(), cinva["GB"].expr(), cinva["boxR"].expr()
```
```text
(12*r_s^2/r^6, 12*r_s^2/r^6, 0)
```

On Schwarzschild $C^2 = E$ and $\Box R = 0$, so both auxiliary fields obey the same equation,
$2\Delta^4\varphi = C^2$.

## 3. The auxiliary fields

Start with static fields that are still unknown functions of $r$. Keeping them symbolic is
cheaper than inserting explicit solutions right away (see {doc}`implementation`).

```python
u = function('u'); w = function('w')
phi = M.scalar_field(u(r), name='phi', latex_name=r'\varphi')
psi = M.scalar_field(w(r), name='psi', latex_name=r'\psi')

mv_phi = calculateMVstruct(geom, phi)
mv_psi = calculateMVstruct(geom, psi)
```

The Paneitz operator turns the equation of motion into an ordinary differential equation in $r$:

```python
pan4_phi = paneitz4(geom, mv_phi)
pan4_psi = paneitz4(geom, mv_psi)
pan4_phi.expr().simplify_full()
```
```text
(r^5*diff(u(r), r, r, r, r) + 4*r^4*diff(u(r), r, r, r) + (r^3*diff(u(r), r, r, r, r)
 - 2*r*diff(u(r), r, r) + 4*diff(u(r), r))*r_s^2 - 2*(r^4*diff(u(r), r, r, r, r)
 + 2*r^3*diff(u(r), r, r, r) - 2*r^2*diff(u(r), r, r) + 2*r*diff(u(r), r))*r_s)/r^5
```

Its static solutions are known in closed form ({mod}`rmvgrav.exact_solutions.schwarzschild`).
To check that the particular solution $\varphi_I$ satisfies $2\Delta^4\varphi_I = C^2$, replace
$u$ and its derivatives:

```python
sol = phi_ss_i(r, r_s)
rule = {diff(u(r), r, k): diff(sol, r, k) for k in range(1, 5)}
rule[u(r)] = sol
lhs = 2*pan4_phi.expr().subs(rule)
(lhs - cinva["CC"].expr()).simplify_full().log_expand().simplify_full()
```
```text
0
```

## 4. The stress-energy tensor

Compute the five building blocks and combine them with symbols for the anomaly coefficients
$b$ and $b'$:

```python
A_pp = calcAtensor(geom, mv_phi, mv_phi)     # A[g; φ, φ]
B_p  = calcBtensor(geom, mv_phi)             # B[g; φ]
A_pq = calcAtensor(geom, mv_phi, mv_psi)     # A[g; φ, ψ]
B_q  = calcBtensor(geom, mv_psi)             # B[g; ψ]
C_p  = calcCtensor(geom, mv_phi)             # C[g; φ]

b, bp = var('b'), var('bp', latex_name=r"b'")
T = bp/2*A_pp + bp*B_p + b*A_pq + b*B_q + b*C_p
T.set_name('T', latex_name='T')
T.tensor_type()
```
```text
(0, 2)
```

## 5. Check the result

The [identities](theory.md#identities-how-the-pieces-fit-together) predict
$T^\mu{}_\mu = 2b'\Delta^4\varphi + 2b\,\Delta^4\psi$ for arbitrary fields:

```python
T.up(g, 0).trace() == 2*bp*pan4_phi + 2*b*pan4_psi
```
```text
True
```

Checks like this one, and the divergence identities, are the quickest way to catch a mistake
in a new calculation.

## 6. Look at the result

Components are accessed by coordinate index (here $0,1,2,3 = t,r,\theta,\phi$). `T[0,0]` is
$T_{tt}$; mixed components $T^\mu{}_\nu$ are obtained by raising the first index:

```python
T.up(g, 0)[0,0].expr()        # T^t_t as a symbolic expression
T.display_comp()              # all non-zero components
```

Each building block remembers its terms, with LaTeX names that state the formula:

```python
list(A_pp.parts)[:3]
```
```text
['A1', 'A2', 'A3']
```
```python
latex(A_pp.parts["A3"])
```
```text
2(\square \varphi)(\nabla_\mu\nabla_\nu\varphi)
```

## Where to go next

- The {doc}`notebooks <notebooks>` reproduce the results of [1] on a general static, spherically
  symmetric spacetime, including time-dependent fields $\varphi = \varphi(r) + 2p\kappa t$.
- {doc}`implementation` explains the data structures and the index conventions used in the source.
- {doc}`api` documents every function.
