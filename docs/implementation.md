# How the code works

This page is for readers who want to follow the source code: how the calculation is organised,
what the intermediate dictionaries contain, the index conventions, and the implementation
choices that make the code differ from the formulas in the papers {cite:p}`MottolaVaulin2006,Mottola:2026emf`.

## The pipeline

Every calculation follows the same four steps. Each step takes the results of the previous ones,
so that no derivative is computed twice.

```text
metric g ──► calculateGeometricStruct ──► geom ──► calculateInvariants ──► cinva
                                           │
scalar field φ ──► calculateMVstruct(geom, φ) ──► mv_phi
scalar field ψ ──► calculateMVstruct(geom, ψ) ──► mv_psi
                                           │
              paneitz4 / dilatationCurrent / currentK / calcAtensor / calcBtensor / calcCtensor / calcDtensor
```

Computing covariant derivatives is by far the most expensive part of the calculation. The
dictionaries `geom` and `mv_phi` cache them: the connection, curvature, and up to three
derivatives of each field are computed **once** and reused by every tensor term.

## The dictionaries

### `geom`: returned by `calculateGeometricStruct(g)`

| key | object | index positions |
|---|---|---|
| `"g"` | the metric (a copy) | $g_{\mu\nu}$ |
| `"nabla"` | Levi-Civita connection | – |
| `"Ric"` | Ricci tensor | $R^{\mu\nu}$, **both up** |
| `"R"` | Ricci scalar | – |
| `"C"` | Weyl tensor | $C^{\mu\nu\rho\sigma}$, **all up** |

### `cinva`: returned by `calculateInvariants(geom)`

| key | object |
|---|---|
| `"CC"` | $C^2$, the square of the Weyl tensor |
| `"GB"` | $E$, the Gauss–Bonnet density |
| `"boxR"` | $\Box R$ |

### `mv_phi`: returned by `calculateMVstruct(geom, phi)`

The name refers to {cite:t}`MottolaVaulin2006`. All tensors have their indices **down**.

| key | object |
|---|---|
| `"f"` | the field $\varphi$ itself (a copy) |
| `"df"` | $\nabla_a\varphi$ |
| `"ddf"` | $\nabla_b\nabla_a\varphi$ |
| `"dddf"` | $\nabla_c\nabla_b\nabla_a\varphi$ |
| `"boxf"` | $\Box\varphi$ |
| `"dboxf"` | $\nabla_a\Box\varphi$ |
| `"ddboxf"` | $\nabla_b\nabla_a\Box\varphi$ |
| `"boxboxf"` | $\Box^2\varphi$ |

## Reading SageManifolds index notation

The source code uses the index notation of SageManifolds. Three rules are enough to read it.

1. **Index strings.** `T["^ij_k"]` labels the indices of a type-(2,1) tensor. A letter that
   appears both up and down is contracted, and a product of labelled tensors is a tensor product
   followed by these contractions. For example,

   ```python
   ricc["^kl"] * dphi["_l"]      # R^{kl} ∇_l φ
   dddpsi.up(g, 0)["^k_kl"]      # g^{ab} ∇_l ∇_b ∇_a ψ = ∇_l □ψ
   ```

2. **Raising and lowering.** `T.up(g, pos)` raises the index in slot `pos` (all indices if
   `pos` is omitted), and `T.down(g, pos)` lowers it.

3. **The derivative index comes last.** `nabla(T)` appends the derivative index *at the end*:
   $(\nabla T)_{ab\,c} = \nabla_c T_{ab}$. This is why `mv["dddf"][a,b,c]` is
   $\nabla_c\nabla_b\nabla_a\varphi$ and not $\nabla_a\nabla_b\nabla_c\varphi$. It matters for
   third derivatives, because $\nabla_c\nabla_b\nabla_a\varphi$ is symmetric only in $a,b$.

## The implemented terms

Each tensor is computed as a sum of terms. $A$, $B$ and $C$ are the expressions of {cite:p}`MottolaVaulin2006`, but several terms
were split or rewritten (product rule, contracted Bianchi identity) so that only the cached
derivatives are needed. $D$ is the expression of {cite:p}`Mottola:2026emf`. Each term is computed in its own block, `if i in indices:`, in
[`stress_tensors.py`](https://github.com/Joachim-Pomper/RMMVGrav/blob/main/src/rmmvgrav/stress_tensors.py).
The tables show the LaTeX label the code attaches to each term, which is the formula it implements.

### A-tensor (`calcATerms`)

| term | implemented expression |
|---|---|
| `A1` | $-2\left(\nabla_{(\mu}\varphi\right)\left(\nabla_{\nu)}\square\psi\right)$ |
| `A2` | $-2\left(\nabla_{(\mu}\psi\right)\left(\nabla_{\nu)}\square\varphi\right)$ |
| `A3` | $2(\square \varphi)(\nabla_\mu\nabla_\nu\psi)$ |
| `A4` | $2(\square \psi)(\nabla_\mu\nabla_\nu\varphi)$ |
| `A5` | $2g^{\rho\sigma}(\nabla_\rho\varphi)(\nabla_\sigma\nabla_\mu\nabla_\nu\psi)$ |
| `A6` | $2g^{\rho\sigma}(\nabla_\rho\psi)(\nabla_\sigma\nabla_\mu\nabla_\nu\varphi)$ |
| `A7` | $-\frac{4}{3}g^{\rho\sigma}\left(\nabla_\sigma \varphi\right)\left(\nabla_\mu\nabla_\nu\nabla_\rho\psi\right)$ |
| `A8` | $-\frac{4}{3}g^{\rho\sigma}\left(\nabla_\sigma \psi\right)\left(\nabla_\mu\nabla_\nu\nabla_\rho\varphi\right)$ |
| `A9` | $\frac{4}{3}R_{\mu\nu}[g^{\rho\sigma}\left(\nabla_\rho\varphi\right)\left(\nabla_\sigma \psi\right)]$ |
| `A10` | $-4 R^\rho_{(\mu}\left(\nabla_{\nu)}\varphi\right)\left(\nabla_{\rho}\psi\right)$ |
| `A11` | $-4 R^\rho_{(\mu}\left(\nabla_{\nu)}\psi\right)\left(\nabla_{\rho}\varphi\right)$ |
| `A12` | $\frac{4}{3}R\left(\nabla_{(\mu}\varphi\right)\left(\nabla_{\nu)}\psi\right)$ |
| `A13` | $-g_{\mu\nu}\square\varphi\square\psi$ |
| `A14` | $\frac{1}{3}g_{\mu\nu}g^{\rho\sigma}\left(\square\nabla_\rho\varphi\right)\left(\nabla_\sigma\psi\right)$ |
| `A15` | $\frac{1}{3}g_{\mu\nu}g^{\rho\sigma}\left(\square\nabla_\rho\psi\right)\left(\nabla_\sigma\varphi\right)$ |
| `A16` | $2g_{\mu\nu}R^{\rho\sigma}\left(\nabla_{\rho}\varphi\right)\left(\nabla_{\sigma}\psi\right)$ |
| `A17` | $-\frac{2}{3} g_{\mu\nu} R \,g^{\rho\sigma}\left(\nabla_\rho \varphi\right)\left(\nabla_\sigma \psi\right)$ |
| `A18` | $\frac{2}{3}g_{\mu\nu}g^{\alpha\beta}g^{\rho\sigma}\left(\nabla_\alpha\nabla_\rho\varphi\right)\left(\nabla_\beta\nabla_\sigma\psi\right)$ |
| `A19` | $-\frac{4}{3}g^{\rho\sigma}\left(\nabla_\mu\nabla_\rho\varphi\right)\left(\nabla_\nu\nabla_\sigma\psi\right)$ |
| `A20` | $-\frac{4}{3}g^{\rho\sigma}\left(\nabla_\nu\nabla_\rho\varphi\right)\left(\nabla_\mu\nabla_\sigma\psi\right)$ |

### B-tensor (`calcBTerms`)

| term | implemented expression |
|---|---|
| `B1` | $-\frac{2}{3} \nabla_\mu\nabla_\nu \square \varphi$ |
| `B2` | $-4\,C_{\mu\;\;\nu}^{\;\;\rho\;\;\sigma}\nabla_\rho \nabla_\sigma\varphi$ |
| `B3` | $-4\,R^\rho_{(\mu}\nabla_{\nu)}\nabla_\rho\varphi$ |
| `B4` | $\frac{8}{3} R_{\mu\nu}\square\varphi$ |
| `B5` | $\frac{4}{3} R \nabla_\mu\nabla_\nu\varphi$ |
| `B6` | $-\frac{2}{3} \left(\nabla_{(\mu} R\right)\left( \nabla_{\nu)}\varphi\right)$ |
| `B7` | $\frac{2}{3} g_{\mu\nu}\square^2 \varphi$ |
| `B8` | $2 g_{\mu\nu} R^{\rho\sigma}\nabla_\rho\nabla_\sigma\varphi$ |
| `B9` | $-\frac{4}{3} g_{\mu\nu}R\square\varphi$ |
| `B10` | $\frac{1}{3}g_{\mu\nu}\, g^{\rho\sigma}\left(\nabla_\rho R\right)\nabla_\sigma\varphi$ |

### C-tensor (`calcCTerms`)

| term | implemented expression |
|---|---|
| `C1` | $4\,\varphi\,\nabla_\alpha \nabla_{(\mu}S_{\nu)}^\alpha$ |
| `C2` | $-4\,\varphi\,\Box S_{\mu\nu}$ |
| `C3` | $8\left(S_{\alpha (\mu;\nu)} -S_{(\nu \mu);\alpha}\right) \nabla^\alpha\varphi$ |
| `C4` | $-4 C_{(\mu\;\;\nu)}^{\;\;\beta\;\;\alpha}\left(\nabla_\alpha \nabla_\beta\varphi\right)$ |
| `C5` | $-2 C_{\mu\;\,\nu}^{\;\,\rho\;\,\sigma} R_{\rho\sigma}\varphi$ |

### D-tensor (`calcDTerms`)

Terms `D1`–`D5` are linear in $\varphi$, `D6`–`D13` quadratic, `D14`–`D16` cubic, and `D17`–`D18` quartic.

| term | implemented expression |
|---|---|
| `D1` | $\frac{2}{3}\nabla_\mu\nabla_\nu\square \varphi$ |
| `D2` | $-\frac{2}{3}g_{\mu\nu}\square^2 \varphi$ |
| `D3` | $-\frac{2}{3}R_{\mu\nu}\square \varphi$ |
| `D4` | $\frac{2}{3}\left(\nabla_{(\mu}R\right)\left(\nabla_{\nu)}\varphi\right)$ |
| `D5` | $-\frac{1}{3}g_{\mu\nu}\left(\nabla^\rho R\right)\nabla_\rho \varphi$ |
| `D6` | $2\left(\nabla_{(\mu}\square \varphi\right)\left(\nabla_{\nu)}\varphi\right)$ |
| `D7` | $-\frac{1}{3}\nabla_\mu\nabla_\nu(\nabla \varphi)^2$ |
| `D8` | $\frac{1}{3}R_{\mu\nu}(\nabla \varphi)^2$ |
| `D9` | $\frac{1}{3}R\,\nabla_\mu \varphi\nabla_\nu \varphi$ |
| `D10` | $-\frac{1}{2}g_{\mu\nu}(\square \varphi)^2$ |
| `D11` | $-g_{\mu\nu}\left(\nabla^\rho\square \varphi\right)\nabla_\rho \varphi$ |
| `D12` | $\frac{1}{3}g_{\mu\nu}\square(\nabla \varphi)^2$ |
| `D13` | $-\frac{1}{6}g_{\mu\nu}R(\nabla \varphi)^2$ |
| `D14` | $\square \varphi\,\nabla_\mu \varphi\nabla_\nu \varphi$ |
| `D15` | $-\left(\nabla_{(\mu}(\nabla \varphi)^2\right)\nabla_{\nu)}\varphi$ |
| `D16` | $\frac{1}{2}g_{\mu\nu}\left(\nabla^\rho(\nabla \varphi)^2\right)\nabla_\rho \varphi$ |
| `D17` | $-\frac{1}{2}(\nabla \varphi)^2\nabla_\mu \varphi\nabla_\nu \varphi$ |
| `D18` | $\frac{1}{8}g_{\mu\nu}\left((\nabla \varphi)^2\right)^2$ |

### Working with the terms

- `calcAtensor`, `calcBtensor`, `calcCtensor` and `calcDtensor` return the sum and keep the individual terms
  in the attribute `.parts`, e.g. `A.parts["A3"]`.
- `calcATerms`, `calcBTerms`, `calcCTerms` and `calcDTerms` return only the dictionary of terms. Use
  `indices=[...]` to compute a subset, which is useful when you are interested in one particular
  contribution.
- `nameplates="full"` (the default) names each term by its formula, as in the tables above. Any
  other value gives short labels such as $A^{(3)}[g, \varphi, \psi]$.

## From the papers to the implementation

The A-, B- and C-tensors in {cite:p}`MottolaVaulin2006`, Sec. III, contain derivatives of products, such as
$\nabla_\mu\nabla_\nu[(\nabla\varphi)\cdot(\nabla\psi)]$, and derivatives of the Weyl tensor.
Evaluating these directly would mean computing new covariant derivatives for every term. The code
instead expands them, so that every term is a product of the quantities cached in `geom` and
`mv_phi`. This section shows how the implemented terms follow from the paper's.

### A-tensor: 13 terms in the paper, 20 in the code

In {cite:p}`MottolaVaulin2006` the A-tensor reads

$$
\begin{aligned}
A_{\mu\nu}[g;\varphi,\psi] = \;
& -2\left(\nabla_{(\mu}\varphi\right)\left(\nabla_{\nu)}\Box\psi\right)
  -2\left(\nabla_{(\mu}\Box\varphi\right)\left(\nabla_{\nu)}\psi\right) \\
& +2g^{\rho\sigma}\nabla_\rho\left[(\nabla_\sigma\varphi)(\nabla_\mu\nabla_\nu\psi)\right]
  +2g^{\rho\sigma}\nabla_\rho\left[(\nabla_\sigma\psi)(\nabla_\mu\nabla_\nu\varphi)\right] \\
& -\tfrac{4}{3}\nabla_\mu\nabla_\nu\left[g^{\rho\sigma}(\nabla_\rho\varphi)(\nabla_\sigma\psi)\right]
  +\tfrac{4}{3}R_{\mu\nu}\,g^{\rho\sigma}(\nabla_\rho\varphi)(\nabla_\sigma\psi) \\
& -4R^\rho_{(\mu}\left(\nabla_{\nu)}\varphi\right)(\nabla_\rho\psi)
  -4R^\rho_{(\mu}\left(\nabla_{\nu)}\psi\right)(\nabla_\rho\varphi)
  +\tfrac{4}{3}R\left(\nabla_{(\mu}\varphi\right)\left(\nabla_{\nu)}\psi\right) \\
& -g_{\mu\nu}\Box\varphi\,\Box\psi
  +\tfrac{1}{3}g_{\mu\nu}\Box\left[g^{\rho\sigma}(\nabla_\rho\varphi)(\nabla_\sigma\psi)\right] \\
& +2g_{\mu\nu}R^{\rho\sigma}(\nabla_\rho\varphi)(\nabla_\sigma\psi)
  -\tfrac{2}{3}g_{\mu\nu}R\,g^{\rho\sigma}(\nabla_\rho\varphi)(\nabla_\sigma\psi).
\end{aligned}
$$

Expanding the derivatives of products with the product rule turns the 3rd, 4th, 5th and 11th
paper terms into several terms each:

| paper term | implemented as |
|---|---|
| $A^{(1)}$, $A^{(2)}$ | `A1`, `A2` |
| $A^{(3)} = 2g^{\rho\sigma}\nabla_\rho[(\nabla_\sigma\varphi)(\nabla_\mu\nabla_\nu\psi)]$ | `A3` + `A5` |
| $A^{(4)}$ (same with $\varphi\leftrightarrow\psi$) | `A4` + `A6` |
| $A^{(5)} = -\tfrac{4}{3}\nabla_\mu\nabla_\nu[(\nabla\varphi)\cdot(\nabla\psi)]$ | `A7` + `A8` + `A19` + `A20` |
| $A^{(6)}$ … $A^{(10)}$ | `A9` … `A13` |
| $A^{(11)} = \tfrac{1}{3}g_{\mu\nu}\Box[(\nabla\varphi)\cdot(\nabla\psi)]$ | `A14` + `A15` + `A18` |
| $A^{(12)}$, $A^{(13)}$ | `A16`, `A17` |

### B-tensor: implemented as in the paper

The ten terms `B1` … `B10` are the terms of {cite:p}`MottolaVaulin2006` without any rewriting.

### C-tensor: 2 terms in the paper, 5 in the code

In {cite:p}`MottolaVaulin2006`, eq. (3.37), the C-tensor reads

$$
C_{\mu\nu}[g;\varphi] =
-4\nabla_\alpha\nabla_\beta\left(C_{(\mu}{}^{\beta}{}_{\nu)}{}^{\alpha}\,\varphi\right)
-2C_\mu{}^\rho{}_\nu{}^\sigma R_{\rho\sigma}\,\varphi .
$$

```{note}
The second term in eq. (3.37) of {cite:p}`MottolaVaulin2006` contains a typo: it states the Ricci tensor twice.
```

The first term needs up to two derivatives of the Weyl tensor. The product rule gives

$$
\nabla_\alpha\nabla_\beta\left(C_{(\mu}{}^{\beta}{}_{\nu)}{}^{\alpha}\varphi\right) =
\left(\nabla_\alpha\nabla_\beta C_{(\mu}{}^{\beta}{}_{\nu)}{}^{\alpha}\right)\varphi
+ 2\left(\nabla_\beta C_{(\mu}{}^{\beta}{}_{\nu)}{}^{\alpha}\right)\nabla_\alpha\varphi
+ C_{(\mu}{}^{\beta}{}_{\nu)}{}^{\alpha}\,\nabla_\alpha\nabla_\beta\varphi ,
$$

where the symmetry $C_{(\mu}{}^{\beta}{}_{\nu)}{}^{\alpha} = C_{(\mu}{}^{\alpha}{}_{\nu)}{}^{\beta}$ was used.
In four dimensions the divergence of the Weyl tensor is fixed by the Schouten tensor
$S_{\mu\nu} = \tfrac{1}{2}\left(R_{\mu\nu} - \tfrac{1}{6}g_{\mu\nu}R\right)$:

$$
\nabla_\beta C_{\mu}{}^{\beta}{}_{\nu}{}^{\alpha} = -2\nabla_{[\nu}S^{\alpha]}{}_{\mu},
\qquad
\nabla_\alpha\nabla_\beta C_{(\mu}{}^{\beta}{}_{\nu)}{}^{\alpha}
= -\nabla_\alpha\nabla_{(\mu}S_{\nu)}{}^{\alpha} + \Box S_{\mu\nu} .
$$

Derivatives of $S_{\mu\nu}$ are much cheaper than derivatives of the Weyl tensor. Inserting these
relations gives the five implemented terms:

| implemented term | origin |
|---|---|
| `C1` $= 4\varphi\,\nabla_\alpha\nabla_{(\mu}S_{\nu)}{}^{\alpha}$ | first part of $\left(\nabla\nabla C\right)\varphi$ |
| `C2` $= -4\varphi\,\Box S_{\mu\nu}$ | second part of $\left(\nabla\nabla C\right)\varphi$ |
| `C3` $= -8\left(\nabla_\beta C_{(\mu}{}^{\beta}{}_{\nu)}{}^{\alpha}\right)\nabla_\alpha\varphi = 8\left(S_{\alpha(\mu;\nu)} - S_{(\nu\mu);\alpha}\right)\nabla^\alpha\varphi$ | the $(\nabla C)(\nabla\varphi)$ term |
| `C4` $= -4C_{(\mu}{}^{\beta}{}_{\nu)}{}^{\alpha}\,\nabla_\alpha\nabla_\beta\varphi$ | the $C\,(\nabla\nabla\varphi)$ term |
| `C5` $= -2C_\mu{}^\rho{}_\nu{}^\sigma R_{\rho\sigma}\varphi$ | second term of (3.37) |

### D-tensor: implemented as in the paper

The 18 terms `D1` … `D18` are the terms of {cite:p}`Mottola:2026emf`, eq. (99), in the same order and without any
rewriting. They contain derivatives of $(\nabla\varphi)^2$ and of $R$, which are not cached in `mv_phi` or
`geom`; `calcDTerms` computes them once at the start, whichever `indices` you request.

```{note}
The first quartic term in eq. (99) of {cite:p}`Mottola:2026emf` appears to contain a typo: it is printed as
$-\tfrac{1}{2}(\Box\varphi)^2\,\nabla_\mu\varphi\nabla_\nu\varphi$. Varying
$\tfrac{1}{4}\left[(\nabla\varphi)^2\right]^2$ gives
$-\tfrac{1}{2}(\nabla\varphi)^2\,\nabla_\mu\varphi\nabla_\nu\varphi$, which is what `D17` implements. Only this form
has four derivatives like all the other terms, and only this form reproduces the trace in eq. (102) of the same paper.
```

## Implementation details worth knowing

**Exact rational coefficients.** The package is written in plain Python (`.py`), not as
`.sage` files, so the Sage preparser does not run on it. In plain Python `2/3` is the float
`0.666…`. All coefficients are therefore written as `Integer(2)/3`, which keeps them exact, and
powers are written as `**` instead of `^`. Keep this in mind when you add code to the package.
In notebooks and `.sage` files the preparser takes care of it.

**Vanishing results.** When a quantity vanishes identically (for example $\Box\varphi = 0$ for a
harmonic field), SageMath returns a shared, immutable zero that cannot be renamed. All naming
therefore goes through the internal helper `rmmvgrav._naming.named`, which names a mutable copy
in that case.

**Progress bars.** All long-running functions print a progress bar. Pass `verbose=False` to
silence it, for example in scripts and tests.

**Simplification.** SageManifolds simplifies every component automatically. For complicated
backgrounds this, not the tensor algebra, dominates the run time. Two habits help:

- Keep unknown functions symbolic (`function('f')(r)`) during the tensor calculation, and
  substitute explicit expressions afterwards with `.subs(...)`. The notebooks do this to impose
  $h = f$ or to insert the exact Schwarzschild solutions.
- Tell Sage the ranges of your variables with `assume(...)`, e.g. `assume(r > r_s)`. This
  matters especially when logarithms are involved.

As a guide, on a general static, spherically symmetric metric with time-dependent fields
$\varphi = \varphi(r) + 2p\kappa t$, computing $A[\varphi,\varphi]$, $B[\varphi]$,
$A[\varphi,\psi]$ and $C[\varphi]$ took about three and a half minutes on the machine used to
develop the package. On Schwarzschild with static fields, the full $T_{\mu\nu}$ took under a
minute.

## Package layout

```text
src/rmmvgrav/
├── __init__.py          public API (from rmmvgrav import *)
├── geometry.py          calculateGeometricStruct, calculateInvariants
├── vacuum.py            calculateMVstruct, paneitz4, dilatationCurrent, currentK
├── stress_tensors.py    calcATerms/calcAtensor, calcBTerms/calcBtensor, calcCTerms/calcCtensor,
│                        calcDTerms/calcDtensor
├── progress.py          DiscreteProgressBar
├── _naming.py           internal: named()
└── exact_solutions/
    ├── schwarzschild.py     static solutions of the auxiliary-field equations
    └── conformally_flat.py  local tensors on conformally flat spacetimes
```
