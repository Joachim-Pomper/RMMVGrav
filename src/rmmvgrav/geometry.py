# Copyright (C) 2026 Joachim Pomper
# SPDX-License-Identifier: MIT
"""Geometric quantities derived from a metric: connection, curvature and the
dimension-four curvature invariants."""

from ._naming import named
from .progress import DiscreteProgressBar


def calculateGeometricStruct(g, verbose=True):
    r"""
    Precompute the curvature quantities of a metric that all later functions need.

    Every function of the package takes the dictionary returned here instead of the
    bare metric, so that the connection and curvature are computed only once.

    INPUT:

    - ``g`` -- a pseudo-Riemannian metric on a 4-dimensional SageMath manifold
      (``M.metric(...)``); its ``latex_name`` is used to name the derived objects
    - ``verbose`` -- boolean (default: ``True``); print a progress bar

    OUTPUT:

    A dictionary with the keys

    - ``"g"`` -- a copy of the metric, `g_{\mu\nu}` (indices down)
    - ``"nabla"`` -- the Levi-Civita connection `\nabla`
    - ``"Ric"`` -- the Ricci tensor with indices **up**, `R^{\mu\nu}`
    - ``"R"`` -- the Ricci scalar `R`
    - ``"C"`` -- the Weyl tensor with all indices **up**, `C^{\mu\nu\rho\sigma}`

    EXAMPLES:

    Schwarzschild spacetime::

        sage: from rmmvgrav import calculateGeometricStruct
        sage: M = Manifold(4, 'M', structure='Lorentzian')
        sage: X.<t,r,th,ph> = M.chart(r't r:(0,+oo) th:(0,pi):\theta ph:(0,2*pi):\phi')
        sage: m = var('m')
        sage: g = M.metric('g')
        sage: g[0,0], g[1,1] = -(1 - 2*m/r), 1/(1 - 2*m/r)
        sage: g[2,2], g[3,3] = r^2, (r*sin(th))^2
        sage: geom = calculateGeometricStruct(g, verbose=False)
        sage: sorted(geom)
        ['C', 'R', 'Ric', 'g', 'nabla']
        sage: geom['R'].expr()
        0
        sage: geom['Ric'].tensor_type(), geom['C'].tensor_type()
        ((2, 0), (4, 0))
    """

    #init a progress bar
    if verbose==True:
        prog_bar = DiscreteProgressBar(5, "Calculating terms :")

    #perform calculations
    geom = {}
    geom["g"] = g.copy()
    geom["g"] = named(geom["g"], g._latex_name) 
    if verbose==True:
        prog_bar.progress()

    geom["nabla"] = g.connection()                   #∇
    if verbose==True:
        prog_bar.progress()
    
    geom["Ric"] = g.ricci().up(g)                    #R^{ab}
    geom["Ric"] = named(geom["Ric"], r" Ric["+g._latex_name+r"]^2_0")
    if verbose==True:
        prog_bar.progress()

    geom["R"] = g.ricci_scalar()
    geom["R"] = named(geom["R"], r" R["+g._latex_name+r"]")          #R
    if verbose==True:
        prog_bar.progress()

    geom["C"] = g.weyl().up(g)                       #C^{abcd}
    geom["C"] = named(geom["C"], r"C["+g._latex_name+r"]^4_0")
    if verbose==True:
        prog_bar.progress()

    return geom

def calculateInvariants(geom, verbose=True):
    r"""
    Compute the dimension-four curvature invariants that appear in the trace anomaly.

    INPUT:

    - ``geom`` -- dictionary returned by :func:`calculateGeometricStruct`
    - ``verbose`` -- boolean (default: ``True``); print a progress bar

    OUTPUT:

    A dictionary of scalar fields with the keys

    - ``"CC"`` -- square of the Weyl tensor,
      `C^2 = R_{\alpha\beta\gamma\delta}R^{\alpha\beta\gamma\delta} - 2R_{\alpha\beta}R^{\alpha\beta} + \tfrac{1}{3}R^2`
    - ``"GB"`` -- Gauss-Bonnet (Euler) density,
      `E = R_{\alpha\beta\gamma\delta}R^{\alpha\beta\gamma\delta} - 4R_{\alpha\beta}R^{\alpha\beta} + R^2`
    - ``"boxR"`` -- `\Box R = g^{\mu\nu}\nabla_\mu\nabla_\nu R`

    The trace anomaly is then
    `\langle T^\mu_\mu\rangle = b\,C^2 + b'\,(E - \tfrac{2}{3}\Box R)`.

    EXAMPLES:

    On Schwarzschild, `C^2 = E = 48 m^2/r^6` and `\Box R = 0`::

        sage: from rmmvgrav import calculateGeometricStruct, calculateInvariants
        sage: M = Manifold(4, 'M', structure='Lorentzian')
        sage: X.<t,r,th,ph> = M.chart(r't r:(0,+oo) th:(0,pi):\theta ph:(0,2*pi):\phi')
        sage: m = var('m')
        sage: g = M.metric('g')
        sage: g[0,0], g[1,1] = -(1 - 2*m/r), 1/(1 - 2*m/r)
        sage: g[2,2], g[3,3] = r^2, (r*sin(th))^2
        sage: geom = calculateGeometricStruct(g, verbose=False)
        sage: cinva = calculateInvariants(geom, verbose=False)
        sage: cinva['CC'].expr(), cinva['GB'].expr(), cinva['boxR'].expr()
        (48*m^2/r^6, 48*m^2/r^6, 0)
    """

    if verbose==True:
        prog_bar = DiscreteProgressBar(6, "Calculating terms :")

    cinva = {}

    g = geom["g"]
    nabla = geom["nabla"]
    riem = g.riemann()
    riemu = riem.up(g)
    riemd = riem.down(g)
    riem2 = riemu["^ijkl"]*riemd["_ijkl"]
    if verbose==True:
        prog_bar.progress()

    riccu = geom["Ric"]
    riccd = riccu.down(g)
    ricc2 = riccu["^ij"]*riccd["_ij"]
    if verbose==True:
        prog_bar.progress()

    rics = geom["R"]
    drics = nabla(rics)
    ddrics = nabla(drics)
    boxrics = ddrics.up(g,0)["^k_k"]
    if verbose==True:
        prog_bar.progress()

    cinva["CC"] = riem2 - 2*ricc2 + rics**2/3
    cinva["CC"] = named(cinva["CC"], r"C^2["+g._latex_name+r"]")
    if verbose==True:
        prog_bar.progress()

    cinva["GB"] = riem2 - 4*ricc2 + rics**2
    cinva["GB"] = named(cinva["GB"], r"E["+g._latex_name+r"]")
    if verbose==True:
        prog_bar.progress()

    cinva["boxR"] = (2*boxrics)*1/2                      # The 2*1/2 multiplication is to make the object mutable. 
    cinva["boxR"] = named(cinva["boxR"], r"\Box R["+g._latex_name+r"]")      # object must be mutable in order for the name to be changeable
    if verbose==True:
        prog_bar.progress()

    return cinva
