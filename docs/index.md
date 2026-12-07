# RMMVgrav

**RMMVgrav** is a [SageMath](https://www.sagemath.org) package for symbolic calculations in
the semi-classical effective theory of gravity of Riegert, Mazur, Mottola and Vaulin
{cite:p}`MottolaVaulin2006,Mottola2017,Mazur:2001aa,Riegert:1984kt`. In this theory
the quantum trace anomaly is described by local auxiliary scalar fields, and the package
computes their stress-energy tensor on any spacetime you can write down in
[SageManifolds](https://sagemanifolds.obspm.fr).

Given a metric $g_{\mu\nu}$ and the auxiliary fields $\varphi$, $\psi$, the package gives you

- the curvature invariants of the trace anomaly, $C^2$, $E$ and $\Box R$;
- the fourth-order conformal (Paneitz) operator $\Delta^4$ that governs the auxiliary fields,
  and its dilatation current;
- the tensors $A_{\mu\nu}[g;\varphi,\psi]$, $B_{\mu\nu}[g;\varphi]$ and $C_{\mu\nu}[g;\varphi]$,
  from which the anomaly-induced stress-energy tensor is assembled,

  $$
  T_{\mu\nu} = \frac{b'}{2}A_{\mu\nu}[g;\varphi,\varphi] + b'B_{\mu\nu}[g;\varphi]
             + b\,A_{\mu\nu}[g;\varphi,\psi] + b\,B_{\mu\nu}[g;\psi] + b\,C_{\mu\nu}[g;\varphi];
  $$

- analytic solutions of the auxiliary-field equations on Schwarzschild, and the local
  stress-energy tensors on conformally flat spacetimes.

## Where to start

| If you want to… | read |
|---|---|
| install the package | {doc}`installation` |
| understand the physics and how it maps onto the code | {doc}`theory` |
| run a first calculation, step by step | {doc}`notebooks/tutorial` |
| understand how the code is organised and why | {doc}`implementation` |
| look up a function | {doc}`api` |
| see full calculations, including the checks against the paper | {doc}`notebooks` |
| run the tests or work on the code | {doc}`developing` |

## License

Copyright © 2026 Joachim Pomper. RMMVgrav, including this documentation and the notebooks, is
released under the [MIT License](https://opensource.org/license/mit); see the `LICENSE` file in
the repository for the full text.

```{toctree}
:hidden:
:maxdepth: 2

installation
theory
notebooks/tutorial
implementation
api
notebooks
developing
references
```
