# Copyright (C) 2026 Joachim Pomper
# SPDX-License-Identifier: MIT
"""The analytic solutions of the scalar field equation on Schwarzschild
(mirrors docs/notebooks/exact_solutions_schwarzschild.ipynb)."""

import pytest
from sage.all import SR, Integer, diff, latex, matrix

from rmmvgrav import calcBtensor, calculateMVstruct, paneitz4
from rmmvgrav.exact_solutions import (
    dphi_ss_8, dphi_ss_h, dphi_ss_i, dphi_ss_q,
    phi_ss_8, phi_ss_h, phi_ss_i, phi_ss_q,
)


def simp(expr):
    # log_expand splits log(r/r_s - 1), log(1 - r_s/r), log(r/r_s) into log(r), log(r_s), log(r - r_s)
    return expr.simplify_full().log_expand().simplify_full()


def conformalon_lhs(ss, sol):
    """2 Delta^4 applied to an explicit function sol(r)."""
    r, phi_fun = ss["r"], ss["phi_fun"]
    rule = {diff(phi_fun(r), r, k): diff(sol, r, k) for k in range(1, 5)}
    rule[phi_fun(r)] = sol
    return 2 * ss["pan4_phi"].subs(rule)


def solutions(ss):
    r, r_s = ss["r"], ss["r_s"]
    return {
        "c": SR(1),
        "h": phi_ss_h(r, r_s),
        "inf": phi_ss_8(r, r_s),
        "q": phi_ss_q(r, r_s),
        "I": phi_ss_i(r, r_s),
    }


def test_invariants(schwarzschild):
    ss = schwarzschild
    cinva = ss["cinva"]
    assert simp(cinva["CC"].expr() - 12 * ss["r_s"] ** 2 / ss["r"] ** 6) == 0
    assert simp(cinva["GB"].expr() - cinva["CC"].expr()) == 0
    assert simp(cinva["boxR"].expr()) == 0


@pytest.mark.parametrize("name", ["c", "h", "inf", "q"])
def test_homogeneous_solutions(schwarzschild, name):
    sol = solutions(schwarzschild)[name]
    assert simp(conformalon_lhs(schwarzschild, sol)) == 0


def test_particular_solution(schwarzschild):
    sol = solutions(schwarzschild)["I"]
    lhs = conformalon_lhs(schwarzschild, sol)
    assert simp(lhs - schwarzschild["cinva"]["CC"].expr()) == 0


@pytest.mark.parametrize("name, dphi", [
    ("h", dphi_ss_h), ("inf", dphi_ss_8), ("q", dphi_ss_q), ("I", dphi_ss_i),
])
def test_first_derivatives(schwarzschild, name, dphi):
    r, r_s = schwarzschild["r"], schwarzschild["r_s"]
    sol = solutions(schwarzschild)[name]
    assert simp(diff(sol, r) - dphi(r, r_s)) == 0


def test_wronskian(schwarzschild):
    """{1, phi_h, phi_inf, phi_q} is a fundamental system: W = 3/((r - r_s)^4 r_s^2) > 0."""
    r, r_s = schwarzschild["r"], schwarzschild["r_s"]
    sols = solutions(schwarzschild)
    basis = [sols[k] for k in ["c", "h", "inf", "q"]]
    wronski = matrix(SR, [[diff(s, r, j) for s in basis] for j in range(4)])
    expected = Integer(3) / ((r - r_s) ** 4 * r_s**2)
    assert simp(wronski.det() - expected) == 0


@pytest.mark.parametrize("field", ["constant", "harmonic"])
def test_fields_with_vanishing_derivatives(schwarzschild, field):
    """Box(phi) = 0 makes Sage return its immutable zero; naming it must not fail."""
    r, r_s, geom = schwarzschild["r"], schwarzschild["r_s"], schwarzschild["geom"]
    M = geom["g"].domain()
    expr = {"constant": SR(1), "harmonic": phi_ss_h(r, r_s)}[field]
    phi = M.scalar_field(expr, name="phi", latex_name=r"\varphi")
    mv_phi = calculateMVstruct(geom, phi, verbose=False)
    assert mv_phi["boxf"] == 0
    assert latex(mv_phi["boxf"]) == r"\square\varphi"
    assert mv_phi["boxf"] is not M.zero_scalar_field()   # shared zero left untouched
    assert paneitz4(geom, mv_phi) == 0
    B = calcBtensor(geom, mv_phi, verbose=False)
    assert B.up(geom["g"], 0).trace() == 0
