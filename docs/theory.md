# Physics background

This page summarises the theory that the package implements: the conformal anomaly, the action that
produces it, the four tensors $A$, $B$, $C$ and $D$ that follow from this action, and the different
field equations that the action leads to. It follows {cite:t}`Mottola:2026emf`; the two-field theory
is that of {cite:t}`MottolaVaulin2006`. The explicit expression of every tensor, term by term, is on
the page {doc}`implementation`.

## Conventions

- Spacetime is 4-dimensional with signature $(-,+,+,+)$, and $\hbar = 1$.
- Curvature conventions are those of SageMath (the same as Misner–Thorne–Wheeler and Wald):
  the Ricci tensor is $R_{\mu\nu} = R^{\rho}{}_{\mu\rho\nu}$, and the 2-sphere has $R > 0$.
- $\nabla$ is the Levi-Civita connection, $\Box = g^{\mu\nu}\nabla_\mu\nabla_\nu$,
  $(\nabla\varphi)^2 = g^{\mu\nu}\nabla_\mu\varphi\nabla_\nu\varphi$, and
  $T_{(\mu\nu)} = \tfrac{1}{2}(T_{\mu\nu} + T_{\nu\mu})$.

## The conformal anomaly

A classically conformal field has a traceless stress-energy tensor. After quantisation on a curved
background the trace no longer vanishes. In four dimensions, and without background gauge fields, its
general form is

$$
\langle T^\mu{}_\mu \rangle = \frac{\mathcal{A}[g]}{\sqrt{-g}} = b'\,E + b\,C^2 + c\,\Box R ,
$$

with the Euler (Gauss–Bonnet) density and the square of the Weyl tensor

$$
\begin{aligned}
E   &= R_{\alpha\beta\gamma\delta}R^{\alpha\beta\gamma\delta} - 4R_{\alpha\beta}R^{\alpha\beta} + R^2 , \\
C^2 &= R_{\alpha\beta\gamma\delta}R^{\alpha\beta\gamma\delta} - 2R_{\alpha\beta}R^{\alpha\beta} + \tfrac{1}{3}R^2 .
\end{aligned}
$$

For $N_S$ conformally coupled scalars, $N_F$ Dirac fermions and $N_V$ vector fields, all free and
massless, the coefficients are {cite:p}`Duff1977,Mottola:2026emf`

$$
b' = -\frac{N_S + 11N_F + 62N_V}{360\,(4\pi)^2}, \qquad
b = \frac{N_S + 6N_F + 12N_V}{120\,(4\pi)^2}, \qquad
c = \frac{N_S + 6N_F + 12N_V}{180\,(4\pi)^2} .
$$

So $b' < 0$ and $b > 0$ for any field content, and $c = \tfrac{2}{3}b$ for free fields. The status of $c$
differs from that of $b'$ and $b$. A local $R^2$ term in the action also produces a $\Box R$ in the trace,
so $c$ can be shifted (or even removed from the anomaly) by adding a local counterterm to the action. {cite:t}`Mottola:2026emf` argues instead that $c$ is a genuine infrared effect and should be kept as it is in the anomaly. The package does not take a side: $c$ is a free parameter.

A combination that appears throughout this page is

$$
d \equiv b' + \tfrac{3}{2}c = \tfrac{3}{2}\left(c + \tfrac{2}{3}b'\right) .
$$

It measures how far the anomaly is from the combination $E - \tfrac{2}{3}\Box R$, which has a
special behaviour under Weyl transformations, as shown in the next section. In terms of $d$,

$$
b'\,E + b\,C^2 + c\,\Box R = b'\left(E - \tfrac{2}{3}\Box R\right) + b\,C^2 + \tfrac{2}{3}d\,\Box R .
$$

**In the code:** `calculateInvariants(geom)` returns $C^2$, $E$ and $\Box R$ under the keys `"CC"`, `"GB"`
and `"boxR"`. The package never fixes $b'$, $b$ and $c$; you multiply the tensors by them yourself.

## The action

The field theory this package implements is the higher-derivative scalar–tensor theory derived in {cite:t}`Mottola:2026emf`, governed by the action

$$
W[g;\varphi] = b'\left(\tfrac{1}{2}S_A[g;\varphi,\varphi] + S_B[g;\varphi]\right) + b\,S_C[g;\varphi] + d\,S_D[g;\varphi] ,
$$

with

$$
\begin{aligned}
S_A[g;\varphi,\psi] &= -\int d^4x\,\sqrt{-g}\;\varphi\,\Delta^4\psi , \\
S_B[g;\varphi] &= \frac{1}{2}\int d^4x\,\sqrt{-g}\,\left(E - \tfrac{2}{3}\Box R\right)\varphi , \\
S_C[g;\varphi] &= \frac{1}{2}\int d^4x\,\sqrt{-g}\;C^2\,\varphi , \\
S_D[g;\varphi] &= \frac{1}{2}\int d^4x\,\sqrt{-g}\,\Big\{\tfrac{2}{3}R\,\Box\varphi + (\Box\varphi)^2
   - \tfrac{1}{3}R\,(\nabla\varphi)^2 - \Box\varphi\,(\nabla\varphi)^2
   + \tfrac{1}{4}\big[(\nabla\varphi)^2\big]^2\Big\} .
\end{aligned}
$$

The actions $S_A$, $S_B$, and $S_C$ are also the building blocks of the scalar–tensor theories of {cite:t}`Fernandes2021,MottolaVaulin2006,Mottola2017,Gabadadze:2023quw`. And these building blocks may even be used to construct actions with more than one scalar field.

The particular feature of these theories is that the stress-energy tensor derived from the action reproduces the anomaly as its trace, so the coefficients $b'$, $b$ and $c$ are fixed from first principles by the underlying quantum field theory.

### The stress-energy tensor: $A$, $B$, $C$ and $D$

Each functional defines one tensor by its metric variation,

$$
X_{\mu\nu} = -\frac{2}{\sqrt{-g}}\,\frac{\delta S_X}{\delta g^{\mu\nu}} , \qquad X = A, B, C, D .
$$

Since $T_{\mu\nu} = -\tfrac{2}{\sqrt{-g}}\,\delta W/\delta g^{\mu\nu}$ is linear in the action, the tensors enter the
stress-energy tensor with the same coefficients as the functionals enter $W$:

$$
T_{\mu\nu}[g;\varphi] = b'\left(\tfrac{1}{2}A_{\mu\nu}[g;\varphi,\varphi] + B_{\mu\nu}[g;\varphi]\right)
  + b\,C_{\mu\nu}[g;\varphi] + d\,D_{\mu\nu}[g;\varphi] .
$$


### Scalar field equations

The scalar field $\varphi$ is dynamical. Its equation of motion is $\delta W/\delta\varphi = 0$. The four functionals
contribute

$$
\begin{aligned}
\frac{1}{\sqrt{-g}}\frac{\delta}{\delta\varphi}\,\tfrac{1}{2}S_A[g;\varphi,\varphi] &= -\Delta^4\varphi , &
\frac{1}{\sqrt{-g}}\frac{\delta S_B}{\delta\varphi} &= \tfrac{1}{2}\left(E - \tfrac{2}{3}\Box R\right), \\
\frac{1}{\sqrt{-g}}\frac{\delta S_C}{\delta\varphi} &= \tfrac{1}{2}C^2 , &
\frac{1}{\sqrt{-g}}\frac{\delta S_D}{\delta\varphi} &= \tfrac{1}{3}\Box R + \tfrac{1}{2}\nabla^\mu K_\mu ,
\end{aligned}
$$

with

$$
K_\mu = \tfrac{2}{3}R\,\nabla_\mu\varphi + 2\nabla_\mu\Box\varphi - \nabla_\mu(\nabla\varphi)^2
      + 2\,\Box\varphi\,\nabla_\mu\varphi - (\nabla\varphi)^2\,\nabla_\mu\varphi .
$$

Adding them with the coefficients of $W$, multiplying by two, and using
$-\tfrac{2}{3}b' + \tfrac{2}{3}d = c$ for the $\Box R$ terms gives the general equation

$$
2b'\,\Delta^4\varphi - d\,\nabla^\mu K_\mu = b'\,E + b\,C^2 + c\,\Box R .
$$

The fourth-order terms are $2b'\,\Box^2\varphi$ from the Paneitz operator and $-2d\,\Box^2\varphi$ from
$K_\mu$. Their sum is $-3c\,\Box^2\varphi$. The parameters thus control two independent properties:

- $d$ decides whether the equation is **linear** ($d = 0$) or **non-linear** ($d \neq 0$);
- $c$ decides whether it is of **fourth order** ($c \neq 0$) or of **second order** ($c = 0$).

With $b' \neq 0$ the two coefficients cannot vanish together.

### The trace of the stress-energy tensor

The four tensors have the following traces for **arbitrary** fields $\varphi$, $\psi$, that is, without using the
field equations:

$$
\begin{aligned}
A^\mu{}_\mu[g;\varphi,\psi] = 0 , \qquad&
B^\mu{}_\mu[g;\varphi] = 2\Delta^4\varphi , \qquad \\
C^\mu{}_\mu[g;\varphi] = 0 , \qquad&
D^\mu{}_\mu[g;\varphi] = -\nabla^\mu K_\mu .
\end{aligned}
$$

Taking the trace of $T_{\mu\nu}$ term by term gives

$$
\begin{aligned}
T^\mu{}_\mu
&= b'\left(0 + 2\Delta^4\varphi\right) + b\cdot 0 + d\left(-\nabla^\mu K_\mu\right) \\
&= 2b'\,\Delta^4\varphi - d\,\nabla^\mu K_\mu ,
\end{aligned}
$$

which is the left-hand side of the general field equation. For an on-shell scalar field the trace is therefore exactly the anomaly,

$$
T^\mu{}_\mu = b'\,E + b\,C^2 + c\,\Box R .
$$

### Conservation of the stress-energy tensor

The four tensors have the following divergences, again for arbitrary $\varphi$, $\psi$:

$$
\begin{aligned}
\nabla^\mu A_{\mu\nu}[g;\varphi,\psi] &= -\Delta^4\psi\,\nabla_\nu\varphi - \Delta^4\varphi\,\nabla_\nu\psi , &
\nabla^\mu B_{\mu\nu}[g;\varphi] &= \tfrac{1}{2}\left(E - \tfrac{2}{3}\Box R\right)\nabla_\nu\varphi , \\
\nabla^\mu C_{\mu\nu}[g;\varphi] &= \tfrac{1}{2}C^2\,\nabla_\nu\varphi , &
\nabla^\mu D_{\mu\nu}[g;\varphi] &= \left(\tfrac{1}{3}\Box R + \tfrac{1}{2}\nabla^\mu K_\mu\right)\nabla_\nu\varphi .
\end{aligned}
$$

This gives in total

$$
\begin{aligned}
\nabla^\mu T_{\mu\nu}
   &= \left[b'\left(-\Delta^4\varphi + \tfrac{1}{2}\left(E - \tfrac{2}{3}\Box R\right)\right)
  + \tfrac{1}{2}b\,C^2 + d\left(\tfrac{1}{3}\Box R + \tfrac{1}{2}\nabla^\mu K_\mu\right)\right]\nabla_\nu\varphi \\
  &= -\tfrac{1}{2}\left[2b'\,\Delta^4\varphi - d\,\nabla^\mu K_\mu - \left(b'\,E + b\,C^2 + c\,\Box R\right)\right]\nabla_\nu\varphi ,
\end{aligned}
$$

and $T_{\mu\nu}$ is conserved on shell.

### Setting up the equations and stress-energy tensor in the code

One pair of expressions covers all one-field cases. Only the value of `c` changes:

```python
g = geom["g"]
b, c, bp = var('b'), var('c'), var('bp', latex_name=r"b'")
d = bp + 3*c/2                          # c = -2*bp/3: linear, c = 0: second order

A = calcAtensor(geom, mv_phi, mv_phi)
B = calcBtensor(geom, mv_phi)
C = calcCtensor(geom, mv_phi)
D = calcDtensor(geom, mv_phi)

T   = bp*(A/2 + B) + b*C + d*D
eom = (2*bp*paneitz4(geom, mv_phi) + d*D.up(g, 0).trace()
       - bp*cinva["GB"] - b*cinva["CC"] - c*cinva["boxR"])     # vanishes on shell
```

This uses $D^\mu{}_\mu = -\nabla^\mu K_\mu$, so `eom` is $T^\mu{}_\mu - \left(b'\,E + b\,C^2 + c\,\Box R\right)$. The package does not impose the equation of motion for
you: solve `eom` $= 0$, or insert a known solution. For $d = 0$ you can leave out `D`, which saves time. The
two-field theory is worked out in the {doc}`notebooks/tutorial`.

## From symbols to code

| Symbol | Function | Returns |
|---|---|---|
| $g$, $\nabla$, $R^{\mu\nu}$, $R$, $C^{\mu\nu\rho\sigma}$ | `calculateGeometricStruct(g)` | dict `geom` |
| $C^2$, $E$, $\Box R$ | `calculateInvariants(geom)` | dict `cinva` |
| $\nabla\varphi$, $\nabla\nabla\varphi$, $\Box\varphi$, … | `calculateMVstruct(geom, phi)` | dict `mv_phi` |
| $\Delta^4\varphi$ | `paneitz4(geom, mv_phi)` | scalar field |
| $J_\mu[\varphi]$ | `dilatationCurrent(geom, mv_phi)` | 1-form |
| $K_\mu[\varphi]$ | `currentK(geom, mv_phi)` | 1-form |
| $A_{\mu\nu}[g;\varphi,\psi]$ | `calcAtensor(geom, mv_phi, mv_psi)` | tensor field, terms in `.parts` |
| $B_{\mu\nu}[g;\varphi]$ | `calcBtensor(geom, mv_phi)` | tensor field, terms in `.parts` |
| $C_{\mu\nu}[g;\varphi]$ | `calcCtensor(geom, mv_phi)` | tensor field, terms in `.parts` |
| $D_{\mu\nu}[g;\varphi]$ | `calcDtensor(geom, mv_phi)` | tensor field, terms in `.parts` |
| $\tfrac{12}{c_{\mathrm{loc}}}\,T^{\mathrm{loc}}_{\mu\nu}$ | `aiset_cf_r2(geom, cinva)` | tensor field |

You define $\varphi$ and $\psi$ as SageMath scalar fields, either as unknown functions (`function('u')(r)`) or
as explicit expressions. The dictionaries are described in detail on the {doc}`implementation` page.
