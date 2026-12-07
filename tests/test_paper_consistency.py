# Copyright (C) 2026 Joachim Pomper
# SPDX-License-Identifier: MIT
"""Traces, conservation laws and the E-tensor of Mottola & Vaulin,
Phys. Rev. D 74, 064004 (2006), on a static spherically symmetric background
(mirrors docs/notebooks/consistency_checks_with_paper.ipynb).

The F-tensor comparison is not included: it deviates from the paper by a term
that looks like a typo there (see the notebook).
"""

import pytest
from sage.all import Integer, diff, expand

from rmmvgrav import calcAtensor, calcBtensor, calcCtensor

pytestmark = pytest.mark.slow


@pytest.fixture(scope="module")
def tensors(spherical):
    s = spherical
    geom, mv_phi, mv_psi = s["geom"], s["mv_phi"], s["mv_psi"]
    return dict(
        A_e=calcAtensor(geom, mv_phi, mv_phi, verbose=False),
        B_e=calcBtensor(geom, mv_phi, verbose=False),
        A_f=calcAtensor(geom, mv_phi, mv_psi, verbose=False),
        C_f=calcCtensor(geom, mv_phi, verbose=False),
    )


def trace(T, g):
    return T.up(g, 0)["^k_k"]


def divergence(T, s):
    return s["geom"]["nabla"](T.up(s["g"], 0))["^k_jk"]


# --- traces ---------------------------------------------------------------

def test_trace_A_phi_phi(spherical, tensors):
    assert trace(tensors["A_e"], spherical["g"]).expr() == 0


def test_trace_B_is_paneitz(spherical, tensors):
    s = spherical
    assert (trace(tensors["B_e"], s["g"]) - 2 * s["pan4_phi"]).expr() == 0


def test_trace_A_phi_psi(spherical, tensors):
    assert trace(tensors["A_f"], spherical["g"]).expr() == 0


def test_trace_C(spherical, tensors):
    assert trace(tensors["C_f"], spherical["g"]).expr() == 0


# --- conservation laws ----------------------------------------------------

def test_conservation_A_phi_phi(spherical, tensors):
    s = spherical
    analytic = -2 * s["pan4_phi"] * s["mv_phi"]["df"]
    assert divergence(tensors["A_e"], s) - analytic == 0


def test_conservation_B(spherical, tensors):
    s = spherical
    cinva = s["cinva"]
    analytic = Integer(1) / 2 * (cinva["GB"] - Integer(2) / 3 * cinva["boxR"]) * s["mv_phi"]["df"]
    assert divergence(tensors["B_e"], s) - analytic == 0


def test_conservation_A_phi_psi(spherical, tensors):
    s = spherical
    analytic = -s["pan4_psi"] * s["mv_phi"]["df"] - s["pan4_phi"] * s["mv_psi"]["df"]
    assert divergence(tensors["A_f"], s) - analytic == 0


def test_conservation_C(spherical, tensors):
    s = spherical
    analytic = Integer(1) / 2 * s["cinva"]["CC"] * s["mv_phi"]["df"]
    assert divergence(tensors["C_f"], s) - analytic == 0


# --- E-tensor against the paper -------------------------------------------

@pytest.fixture(scope="module")
def paper_e(spherical):
    """Components of E^mu_nu quoted in the paper for f(r) = h(r)."""
    s = spherical
    r, f_fun, phi_fun = s["r"], s["f_fun"], s["phi_fun"]
    kappa, p = s["kappa"], s["p"]

    phi0 = phi_fun(r)
    phi1 = diff(phi0, r)
    phi2 = diff(phi1, r)
    phi3 = diff(phi2, r)

    f0 = f_fun(r)
    f1 = diff(f0, r)
    f2 = diff(f1, r)
    f3 = diff(f2, r)
    f4 = diff(f3, r)

    seom_term_e = Integer(2)/9*(f0*f4 + f1*f3)
    seom_term_e += Integer(4)/9*(3*f0*f3 + 2*f1*f2)/r
    seom_term_e += Integer(4)/9*(4*f0*f2 - 3*f2 + 2*f1**2)/r**2
    seom_term_e += Integer(8)/9*f1*(1-2*f0)/r**3
    seom_term_e += -Integer(8)/9*f0*(1-f0)/r**4

    # E^t_t
    e_tt_mv = f0**2*1/6*(2*phi3*phi1 - phi2**2)
    e_tt_mv += 4*f0/3*(f1-f0/r)*phi2*phi1
    e_tt_mv += Integer(1)/3*(2*f0*f2+f1**2-2*f0*(1+2*f0)/r**2)*phi1**2
    e_tt_mv += 2*p**2*kappa**2*f1**2/f0**2
    e_tt_mv += -8*p**2*kappa**2/(3*f0)*(f2 + f1/r + (1-f0)/r**2)
    e_tt_mv += -f0*f1*phi3/3
    e_tt_mv += -Integer(2)/9*(f0*f2/2 + 3*f1**2 + 8*f0*f1/r + 14*f0*(1-f0)/r**2)*phi2
    e_tt_mv += -Integer(2)/9*(f0*f3/2 + 2*f1*f2 + (9*f0*f2 + 8*f1**2)/r + (5-17*f0)*f1/r**2 + 6*f0*(1-f0)/r**3)*phi1
    e_tt_mv += seom_term_e

    # E^r_r
    e_rr_mv = -f0**2*phi1*phi3
    e_rr_mv += f0**2*phi2**2/2
    e_rr_mv += -4*f0/3*(f1+f0/r)*phi1*phi2
    e_rr_mv += Integer(1)/3*(-2*f0*f2+f1**2 - 8*f0*f1/r+2*f0*(1+2*f0)/r**2)*phi1**2
    e_rr_mv += -2*kappa**2*p**2*f1**2/(3*f0**2)
    e_rr_mv += 8*kappa**2*p**2*(f1+(1-f0)/r)/(3*r*f0)
    e_rr_mv += f0*(f1+4*f0/r)*phi3/3
    e_rr_mv += (2*f1**2-f0*f2 + 8*f0*f1/r + 8*f0**2/r**2)*phi2/3
    e_rr_mv += (f0*f3/3 + 2*f0*f2/r + 2*(3*f0-1)/r**2*(f1-Integer(2)/3*f0/r))*phi1

    # E^theta_theta
    e_thth_mv = f0**2/3*(phi1*phi3-phi2**2/2)
    e_thth_mv += 4*f0**2/(3*r)*phi1*phi2
    e_thth_mv += f1/3*(-f1+4*f0/r)*phi1**2
    e_thth_mv += 2*kappa**2*p**2/(3*f0**2)*(2*f0*f2-f1**2)
    e_thth_mv += -2*f0**2/(3*r)*phi3
    e_thth_mv += 2*f0/9*(f2-2*f1/r+(7-13*f0)/r**2)*phi2
    e_thth_mv += Integer(2)/9*(-f0*f3/2 + f1*f2 + 4*f1**2/r + (7-22*f0)*f1/r**2 + 6*f0**2/r**3)*phi1
    e_thth_mv += seom_term_e

    return dict(seom=seom_term_e, tt=e_tt_mv, rr=e_rr_mv, thth=e_thth_mv)


@pytest.fixture(scope="module")
def our_e(spherical, tensors):
    """Our E^mu_nu = A[g;phi,phi]/2 + B[g;phi] with h = f, plus the on-shell-zero
    term 2/3 (Delta^4 phi - (E - 2/3 Box R)/2) used to match the paper's form."""
    s = spherical
    r, f_fun, h_fun, g = s["r"], s["f_fun"], s["h_fun"], s["g"]
    vacuum_rule = {diff(h_fun(r), r, k): diff(f_fun(r), r, k) for k in range(5)}

    etensor = (Integer(1) / 2 * tensors["A_e"] + tensors["B_e"]).up(g, 0)
    type_a = s["cinva"]["GB"] - Integer(2) / 3 * s["cinva"]["boxR"]
    return dict(
        rule=vacuum_rule,
        type_a=type_a.expr().subs(vacuum_rule),
        swap=(Integer(2) / 3 * (s["pan4_phi"] - type_a / 2)).expr().subs(vacuum_rule),
        tt=etensor[0, 0].expr().subs(vacuum_rule),
        rr=etensor[1, 1].expr().subs(vacuum_rule),
        thth=etensor[2, 2].expr().subs(vacuum_rule),
    )


def test_e_tensor_seom_term(our_e, paper_e):
    assert expand(our_e["type_a"] / 3 - paper_e["seom"]) == 0


def test_e_tensor_tt(our_e, paper_e):
    assert expand(our_e["tt"] - our_e["swap"] - paper_e["tt"]) == 0


def test_e_tensor_rr(our_e, paper_e):
    assert expand(our_e["rr"] - paper_e["rr"]) == 0


def test_e_tensor_thth(our_e, paper_e):
    assert expand(our_e["thth"] - our_e["swap"] - paper_e["thth"]) == 0
