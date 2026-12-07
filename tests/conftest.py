# Copyright (C) 2026 Joachim Pomper
# SPDX-License-Identifier: MIT
"""Shared backgrounds for the test-suite.

The tests run as plain Python (no Sage preparser), so integer fractions must be
written as ``Integer(1)/3`` and powers as ``**``.
"""

import pytest
from sage.all import Manifold, assume, forget, function, sin, var

from rmmvgrav import (
    calculateGeometricStruct,
    calculateInvariants,
    calculateMVstruct,
    paneitz4,
)

SPHERICAL_CHART = r"t r:(0,+oo) th:(0,pi):\theta ph:(0,2*pi):\phi"


@pytest.fixture(scope="session")
def schwarzschild():
    """Schwarzschild exterior with a static scalar field phi(r)."""
    r_s = var("r_s", latex_name=r"r_s")
    assume(r_s > 0)

    M = Manifold(4, "M_ss", latex_name=r"\mathcal{M}", structure="Lorentzian")
    sph = M.chart(SPHERICAL_CHART)
    t, r, th, ph = sph[:]
    assume(r > r_s)

    g = M.metric(name="g", latex_name="g")
    g[0, 0] = -(1 - r_s / r)
    g[1, 1] = 1 / (1 - r_s / r)
    g[2, 2] = r**2
    g[3, 3] = r**2 * sin(th) ** 2

    geom = calculateGeometricStruct(g, False)
    cinva = calculateInvariants(geom, False)

    phi_fun = function("phi_fun", latex_name=r"\varphi")
    phi = M.scalar_field(name="phi", latex_name=r"\varphi")
    phi.add_expr(phi_fun(r), sph)
    mv_phi = calculateMVstruct(geom, phi, False)
    pan4_phi = paneitz4(geom, mv_phi).expr()

    yield dict(r=r, r_s=r_s, g=g, geom=geom, cinva=cinva,
               phi_fun=phi_fun, pan4_phi=pan4_phi)

    forget(r > r_s)
    forget(r_s > 0)


@pytest.fixture(scope="session")
def spherical():
    """General static, spherically symmetric metric with the scalar fields
    phi = phi(r) + 2 p kappa t and psi = psi(r) + 2 p' kappa t of Mottola-Vaulin."""
    M = Manifold(4, "M_sph", latex_name=r"\mathcal{M}", structure="Lorentzian")
    sph = M.chart(SPHERICAL_CHART)
    t, r, th, ph = sph[:]

    f_fun = function("f")
    h_fun = function("h")
    g = M.metric(name="g", latex_name="g")
    g[0, 0] = -f_fun(r)
    g[1, 1] = 1 / h_fun(r)
    g[2, 2] = r**2
    g[3, 3] = r**2 * sin(th) ** 2

    geom = calculateGeometricStruct(g, False)
    cinva = calculateInvariants(geom, False)

    kappa = var("kappa", latex_name=r"\kappa")
    p = var("p")
    pp = var("pp", latex_name=r"p^\prime")

    phi_fun = function("phi_fun", latex_name=r"\varphi")
    phi = M.scalar_field(name="phi", latex_name=r"\varphi")
    phi.add_expr(phi_fun(r) + 2 * p * kappa * t, sph)

    psi_fun = function("psi_fun", latex_name=r"\psi")
    psi = M.scalar_field(name="psi", latex_name=r"\psi")
    psi.add_expr(psi_fun(r) + 2 * pp * kappa * t, sph)

    mv_phi = calculateMVstruct(geom, phi, False)
    mv_psi = calculateMVstruct(geom, psi, False)

    return dict(
        t=t, r=r, g=g, geom=geom, cinva=cinva,
        f_fun=f_fun, h_fun=h_fun, phi_fun=phi_fun,
        kappa=kappa, p=p, pp=pp,
        mv_phi=mv_phi, mv_psi=mv_psi,
        pan4_phi=paneitz4(geom, mv_phi), pan4_psi=paneitz4(geom, mv_psi),
    )
