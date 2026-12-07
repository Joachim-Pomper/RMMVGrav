# Copyright (C) 2026 Joachim Pomper
# SPDX-License-Identifier: MIT
r"""
Local curvature tensors that give the anomaly-induced stress-energy tensor
("aiset") on conformally flat spacetimes.

On a conformally flat spacetime (`C_{\mu\nu\rho\sigma} = 0`) the anomaly-induced
stress-energy tensor of the state conformal to the Minkowski vacuum is local in the
curvature. It is a combination of the two tensors below, which come from varying the
Gauss-Bonnet integral and the `\int R^2` integral. Their traces,
`E` and `12\,\Box R` respectively, are checked in the examples.

EXAMPLES:

Spatially flat FLRW in conformal time is conformally flat::

    sage: from rmmvgrav import calculateGeometricStruct, calculateInvariants
    sage: from rmmvgrav.exact_solutions import aiset_cf_gb, aiset_cf_r2
    sage: M = Manifold(4, 'M', structure='Lorentzian')
    sage: X.<t,x,y,z> = M.chart()
    sage: a = function('a')
    sage: g = M.metric('g')
    sage: g[0,0], g[1,1], g[2,2], g[3,3] = -a(t)^2, a(t)^2, a(t)^2, a(t)^2
    sage: geom = calculateGeometricStruct(g, verbose=False)
    sage: cinva = calculateInvariants(geom, verbose=False)
    sage: aiset_cf_gb(geom).up(g, 0).trace() == cinva['GB']
    True
    sage: aiset_cf_r2(geom, cinva).up(g, 0).trace() == 12*cinva['boxR']
    True
"""

from sage.all import Integer


def aiset_cf_gb(geom, verbose=True):
    r"""
    Tensor obtained from varying the Gauss-Bonnet integral, valid when the Weyl tensor
    vanishes:

    .. MATH::

        2R_{\mu\kappa}R^{\kappa}_{\;\nu} - \tfrac{4}{3}R\,R_{\mu\nu}
        + g_{\mu\nu}\left(\tfrac{1}{2}R^2 - R_{\alpha\beta}R^{\alpha\beta}\right).

    INPUT:

    - ``geom`` -- dictionary returned by
      :func:`~rmmvgrav.geometry.calculateGeometricStruct`
    - ``verbose`` -- unused

    OUTPUT:

    A rank-2 covariant tensor field.
    """

    g      = geom["g"]
    ric_d  = geom["Ric"].down(g)
    ric_u  = geom["Ric"].up(g)
    ric_2  = ric_d["_kl"]*ric_u["^kl"]
    result = 2*ric_d.contract(1, ric_d.up(g,0), 0)          # 2 R_{ak} R^{k}_{b}
    result = result - Integer(4)/3 * geom["R"]*ric_d
    result = result + g*(Integer(1)/2 * geom["R"] * geom["R"] - ric_2)

    return result

def aiset_cf_r2(geom, cinva, verbose=True):
    r"""
    Tensor obtained from varying the `\int R^2` integral:

    .. MATH::

        4\left(R\,R_{\mu\nu} - \nabla_\mu\nabla_\nu R\right)
        - g_{\mu\nu}\left(R^2 - 4\,\Box R\right).

    INPUT:

    - ``geom`` -- dictionary returned by
      :func:`~rmmvgrav.geometry.calculateGeometricStruct`
    - ``cinva`` -- dictionary returned by
      :func:`~rmmvgrav.geometry.calculateInvariants` (for `\Box R`)
    - ``verbose`` -- unused

    OUTPUT:

    A rank-2 covariant tensor field.
    """

    g      = geom["g"]
    result = geom["R"]*geom["Ric"].down(g) - geom["nabla"](geom["nabla"](geom["R"]))
    result = 4*result - g*(geom["R"]*geom["R"] - 4*cinva["boxR"])

    return result