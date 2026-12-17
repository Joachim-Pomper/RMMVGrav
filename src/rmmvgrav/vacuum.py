# Copyright (C) 2026 Joachim Pomper
# SPDX-License-Identifier: MIT
"""Derivatives of the auxiliary scalar fields, the Paneitz operator,
the dilatation current and the current K."""

from sage.all import Integer

from ._naming import named
from .progress import DiscreteProgressBar


def calculateMVstruct(geom, scalar_field, verbose=True):
    r"""
    Precompute all covariant derivatives of an auxiliary scalar field (`\varphi` or
    `\psi`) that the A-, B-, C- and D-tensors and the Paneitz operator need.

    The name refers to Mottola-Vaulin (MV); the returned dictionary is called
    ``mv_phi`` or ``mv_psi`` throughout the package.

    INPUT:

    - ``geom`` -- dictionary returned by
      :func:`~rmmvgrav.geometry.calculateGeometricStruct`
    - ``scalar_field`` -- a scalar field on the same manifold
      (``M.scalar_field(...)``); its ``latex_name`` is used to name derived objects
    - ``verbose`` -- boolean (default: ``True``); print a progress bar

    OUTPUT:

    A dictionary with the keys below. All tensors have their indices **down**.
    SageMath appends the derivative index *last*, so for example
    ``mv["dddf"][a,b,c]`` is `\nabla_c\nabla_b\nabla_a f`.

    - ``"f"`` -- a copy of the field `f`
    - ``"df"`` -- `\nabla_a f`
    - ``"ddf"`` -- `\nabla_b\nabla_a f`
    - ``"dddf"`` -- `\nabla_c\nabla_b\nabla_a f`
    - ``"boxf"`` -- `\Box f = g^{ab}\nabla_a\nabla_b f`
    - ``"dboxf"`` -- `\nabla_a \Box f`
    - ``"ddboxf"`` -- `\nabla_b\nabla_a \Box f`
    - ``"boxboxf"`` -- `\Box^2 f`

    EXAMPLES:

    In Minkowski space `\Box` is the flat wave operator::

        sage: from rmmvgrav import calculateGeometricStruct, calculateMVstruct
        sage: M = Manifold(4, 'M', structure='Lorentzian')
        sage: X.<t,x,y,z> = M.chart()
        sage: g = M.metric('g')
        sage: g[0,0], g[1,1], g[2,2], g[3,3] = -1, 1, 1, 1
        sage: geom = calculateGeometricStruct(g, verbose=False)
        sage: phi = M.scalar_field(function('u')(t, x), name='phi', latex_name=r'\varphi')
        sage: mv_phi = calculateMVstruct(geom, phi, verbose=False)
        sage: sorted(mv_phi)
        ['boxboxf', 'boxf', 'dboxf', 'ddboxf', 'dddf', 'ddf', 'df', 'f']
        sage: mv_phi['boxf'].expr()
        -diff(u(t, x), t, t) + diff(u(t, x), x, x)
        sage: mv_phi['dddf'].tensor_type()
        (0, 3)
    """

    if verbose==True:
        prog_bar = DiscreteProgressBar(7, "Calculating terms :")

    mv = {}
    mv["f"] = scalar_field.copy()                   
    mv["f"] = named(mv["f"], scalar_field._latex_name)

    mv["df"] = geom["nabla"](mv["f"])    
    if verbose==True:
        prog_bar.progress()

    mv["ddf"] = geom["nabla"](mv["df"])        
    if verbose==True:
        prog_bar.progress()

    mv["boxf"] = mv["ddf"].up(geom["g"], 0)['^k_k']  
    mv["boxf"] = named(mv["boxf"], r"\square"+scalar_field._latex_name)
    if verbose==True:
        prog_bar.progress()

    mv["dddf"] = geom["nabla"](mv["ddf"])  
    if verbose==True:
        prog_bar.progress() 

    mv["dboxf"] = geom["nabla"](mv["boxf"])  
    if verbose==True:
        prog_bar.progress()   

    mv["ddboxf"] = geom["nabla"](mv["dboxf"])
    if verbose==True:
        prog_bar.progress()

    mv["boxboxf"] = mv["ddboxf"].up(geom["g"], 0)['^k_k']     
    mv["boxboxf"] = named(mv["boxboxf"], r"\square^2"+scalar_field._latex_name)
    if verbose==True:
        prog_bar.progress()

    return mv

def paneitz4(geom, mv_f):
    r"""
    Apply the fourth-order conformally invariant (Paneitz / Riegert) operator to a
    scalar field:

    .. MATH::

        \Delta^4 f = \Box^2 f + 2 R^{\mu\nu}\nabla_\mu\nabla_\nu f
        - \tfrac{2}{3} R\,\Box f + \tfrac{1}{3}(\nabla^\mu R)\nabla_\mu f .

    The auxiliary fields obey `\Delta^4\varphi = \tfrac{1}{2}(E - \tfrac{2}{3}\Box R)` and
    `\Delta^4\psi = \tfrac{1}{2}C^2` (without additional matter terms and without the
    D-tensor, see :func:`~rmmvgrav.stress_tensors.calcDtensor`).

    INPUT:

    - ``geom`` -- dictionary returned by
      :func:`~rmmvgrav.geometry.calculateGeometricStruct`
    - ``mv_f`` -- dictionary returned by :func:`calculateMVstruct` for the field `f`

    OUTPUT:

    The scalar field `\Delta^4 f`.

    EXAMPLES:

    The constant and `\log(1 - 2m/r)` are static solutions of the homogeneous equation
    on Schwarzschild::

        sage: from rmmvgrav import calculateGeometricStruct, calculateMVstruct, paneitz4
        sage: M = Manifold(4, 'M', structure='Lorentzian')
        sage: X.<t,r,th,ph> = M.chart(r't r:(0,+oo) th:(0,pi):\theta ph:(0,2*pi):\phi')
        sage: m = var('m')
        sage: g = M.metric('g')
        sage: g[0,0], g[1,1] = -(1 - 2*m/r), 1/(1 - 2*m/r)
        sage: g[2,2], g[3,3] = r^2, (r*sin(th))^2
        sage: geom = calculateGeometricStruct(g, verbose=False)
        sage: phi = M.scalar_field(log(1 - 2*m/r), name='phi', latex_name=r'\varphi')
        sage: mv_phi = calculateMVstruct(geom, phi, verbose=False)
        sage: paneitz4(geom, mv_phi).expr().simplify_full()
        0
    """

    # extract required quantities
    g = geom["g"]
    nabla = geom["nabla"]
    ricc = geom["Ric"]
    rics = geom["R"]
    
    df = mv_f["df"]
    ddf = mv_f["ddf"]

    # term 1
    term1 = mv_f["boxboxf"]
    
    # term 2
    term2 = 2*ricc["^kj"]*ddf["_kj"]
    
    # term 3
    term3 = -Integer(2)/3*rics*mv_f["boxf"]

    # term 4
    term4 = nabla(rics).up(g)
    term4 = term4["^k"]*df["_k"]/3

    d4phi = term1+term2+term3+term4
    d4phi = named(d4phi, R"\Delta^4 "+ mv_f["f"]._latex_name)
    
    return d4phi

def dilatationCurrent(geom, mv_phi):
    r"""
    Compute the dilatation current `J_\mu[\varphi]`, whose divergence is the
    Paneitz operator, `\nabla^\mu J_\mu = \Delta^4\varphi`:

    .. MATH::

        J_\mu = \nabla_\mu\Box\varphi + 2 R_\mu^{\;\nu}\nabla_\nu\varphi
        - \tfrac{2}{3} R\,\nabla_\mu\varphi .

    INPUT:

    - ``geom`` -- dictionary returned by
      :func:`~rmmvgrav.geometry.calculateGeometricStruct`
    - ``mv_phi`` -- dictionary returned by :func:`calculateMVstruct`

    OUTPUT:

    The 1-form `J_\mu` (index down).

    EXAMPLES:

    Check `\nabla^\mu J_\mu = \Delta^4\varphi` for a static field on Schwarzschild::

        sage: from rmmvgrav import (calculateGeometricStruct, calculateMVstruct,
        ....:                          paneitz4, dilatationCurrent)
        sage: M = Manifold(4, 'M', structure='Lorentzian')
        sage: X.<t,r,th,ph> = M.chart(r't r:(0,+oo) th:(0,pi):\theta ph:(0,2*pi):\phi')
        sage: m = var('m')
        sage: g = M.metric('g')
        sage: g[0,0], g[1,1] = -(1 - 2*m/r), 1/(1 - 2*m/r)
        sage: g[2,2], g[3,3] = r^2, (r*sin(th))^2
        sage: geom = calculateGeometricStruct(g, verbose=False)
        sage: phi = M.scalar_field(function('u')(r), name='phi', latex_name=r'\varphi')
        sage: mv_phi = calculateMVstruct(geom, phi, verbose=False)
        sage: J = dilatationCurrent(geom, mv_phi)
        sage: J.tensor_type()
        (0, 1)
        sage: geom['nabla'](J.up(g)).trace() == paneitz4(geom, mv_phi)
        True
    """

    # extract quantities from mv vacuum structs
    dphi    = mv_phi["df"]          #\nabla_a \phi
    ddphi   = mv_phi["ddf"]         #\nabla_b\nabla_a \phi
    dddphi  = mv_phi["dddf"]        #\nabla_c\nabla_b\nabla_a \phi
    boxphi  = mv_phi["boxf"]        #\square \phi
    dboxphi = mv_phi["dboxf"]       #\nabla_a box\phi
    phi_str = mv_phi["f"]._latex_name

    # extract quantities from geometry
    g = geom["g"]
    nabla = geom["nabla"]           #\nabla_a
    ricc  = geom["Ric"]             #R^{ab}
    rics  = geom["R"]               #R
    g_str = g._latex_name

    # J1 term
    j1 = dboxphi

    # j2 term
    j2 = 2*ricc["^kl"]*dphi["_l"]
    j2 = j2.down(g)

    # J3 term
    j3 = -Integer(2)/3*rics*dphi

    # Result
    j_dil = j1 + j2 + j3
    j_dil = named(j_dil, r"J^\mathrm{Dil.}["+phi_str+"]")

    return j_dil


def currentK(geom, mv_phi):
    r"""
    Compute the current `K_\mu[\varphi]`, whose divergence gives the trace of the
    D-tensor, `D^\mu_{\;\mu} = -\nabla^\mu K_\mu`:

    .. MATH::

        K_\mu = \tfrac{2}{3}R\,\nabla_\mu\varphi + 2\nabla_\mu\Box\varphi
        - \nabla_\mu(\nabla\varphi)^2 + 2\,\Box\varphi\,\nabla_\mu\varphi
        - (\nabla\varphi)^2\,\nabla_\mu\varphi .

    INPUT:

    - ``geom`` -- dictionary returned by
      :func:`~rmmvgrav.geometry.calculateGeometricStruct`
    - ``mv_phi`` -- dictionary returned by :func:`calculateMVstruct`

    OUTPUT:

    The 1-form `K_\mu` (index down).

    EXAMPLES:

    Check `D^\mu_{\;\mu} = -\nabla^\mu K_\mu` on a spatially flat FLRW metric,
    where `R \neq 0`::

        sage: from rmmvgrav import (calculateGeometricStruct, calculateMVstruct,
        ....:                          calcDtensor, currentK)
        sage: M = Manifold(4, 'M', structure='Lorentzian')
        sage: X.<t,x,y,z> = M.chart()
        sage: a = function('a')(t)
        sage: g = M.metric('g')
        sage: g[0,0], g[1,1], g[2,2], g[3,3] = -1, a^2, a^2, a^2
        sage: geom = calculateGeometricStruct(g, verbose=False)
        sage: phi = M.scalar_field(function('u')(t), name='phi', latex_name=r'\varphi')
        sage: mv_phi = calculateMVstruct(geom, phi, verbose=False)
        sage: K = currentK(geom, mv_phi)
        sage: K.tensor_type()
        (0, 1)
        sage: D = calcDtensor(geom, mv_phi, verbose=False)
        sage: D.up(g, 0).trace() == -geom['nabla'](K.up(g)).trace()
        True
    """

    dphi = mv_phi["df"]             #\nabla_a \phi
    boxphi = mv_phi["boxf"]         #\square \phi
    phi_str = mv_phi["f"]._latex_name
    grad2 = dphi.up(geom["g"])["^k"]*dphi["_k"]     #(\nabla\phi)^2

    k1 = Integer(2)/3*geom["R"]*dphi
    k2 = 2*mv_phi["dboxf"]
    k3 = -geom["nabla"](grad2)
    k4 = 2*boxphi*dphi
    k5 = -grad2*dphi

    k = k1 + k2 + k3 + k4 + k5
    k = named(k, r"K["+phi_str+"]")

    return k
