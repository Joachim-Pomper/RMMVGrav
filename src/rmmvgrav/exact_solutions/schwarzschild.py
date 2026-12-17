# Copyright (C) 2026 Joachim Pomper
# SPDX-License-Identifier: MIT
r"""
Analytic static solutions of the scalar field equation on Schwarzschild.

On the Schwarzschild exterior `r > r_s` (with `r_s = 2GM`) we have `E = C^2 = 12 r_s^2/r^6`
and `\Box R = 0`, so for a static field `\varphi(r)` both auxiliary-field equations
reduce to the fourth-order ODE

.. MATH::

    2\Delta^4\varphi = \alpha\, C^2 , \qquad \alpha \text{ constant}.

Its general solution is

.. MATH::

    \varphi = c_0 + c_h\,\varphi_h + c_\infty\,\varphi_\infty + c_q\,\varphi_q
    + \alpha\,\varphi_I ,

where `\{1, \varphi_h, \varphi_\infty, \varphi_q\}` is a fundamental system of the
homogeneous equation (their Wronskian is `3/((r - r_s)^4 r_s^2) > 0`) and `\varphi_I`
is a particular solution with `2\Delta^4\varphi_I = C^2`.

Every function takes the radial coordinate ``r`` and the Schwarzschild radius ``r_s``
(symbolic expressions or numbers) and returns a symbolic expression. ``dphi_ss_X`` is
the radial derivative `\varphi_X'` of ``phi_ss_X``, written out explicitly.

These statements are checked in ``tests/test_schwarzschild.py`` and in the notebook
``docs/notebooks/exact_solutions_schwarzschild.ipynb``.

EXAMPLES::

    sage: from rmmvgrav.exact_solutions import phi_ss_h, dphi_ss_h
    sage: r, r_s = var('r r_s')
    sage: phi_ss_h(r, r_s)
    log(-r_s/r + 1)
    sage: (diff(phi_ss_h(r, r_s), r) - dphi_ss_h(r, r_s)).simplify_full()
    0
"""

from sage.all import log, polylog


def big_f_aux(r, r_s):
    r"""
    Auxiliary function used in `\varphi_q` and `\varphi_I`:

    .. MATH::

        F(r) = \mathrm{Li}_2\!\left(\frac{r_s}{r}\right)
        - \frac{r(r + 2r_s)}{2r_s^2}\log\frac{r}{r_s}
        + \frac{r^2 + 2r_s r - 3r_s^2}{2r_s^2}\log\!\left(\frac{r}{r_s} - 1\right)
    """
    return (
        polylog(2, r_s / r)
        - r * (r + 2 * r_s) / (2 * r_s**2) * log(r/r_s)
        + (r**2 + 2 * r_s * r - 3 * r_s**2)
        / (2 * r_s**2)
        * log(r / r_s - 1)
    )

def phi_ss_h(r, r_s):
    r"""
    Homogeneous solution `\varphi_h = \log(1 - r_s/r)`, logarithmically divergent at
    the horizon.
    """
    return log(1 - r_s / r)

def dphi_ss_h(r,r_s):
    r"""Radial derivative `\varphi_h' = r_s / (r(r - r_s))`."""
    return r_s/(r*(r-r_s))

def phi_ss_8(r, r_s):
    r"""
    Homogeneous solution `\varphi_\infty = \frac{(r + r_s)^2}{2r_s^2} + \log\frac{r}{r_s}`,
    growing like `r^2` at infinity (the ``8`` in the name stands for `\infty`).
    """
    return (r + r_s)**2 /(2*r_s**2) + log(r/r_s)

def dphi_ss_8(r,r_s):
    r"""Radial derivative `\varphi_\infty' = \frac{1}{r_s}\left(\frac{r}{r_s} + 1 + \frac{r_s}{r}\right)`."""
    return (r/r_s + 1 +r_s/r)/r_s

def dphi_ss_q(r,r_s):
    r"""Radial derivative `\varphi_q'` of :func:`phi_ss_q`."""
    return 1/(3*r_s)*(r/r_s + 1 +r_s/r)*log(1-r_s/r) - r_s/(3*r*(r-r_s))*log(r/r_s) - (3*r_s+r)/(6*r*r_s)

def phi_ss_q(r, r_s):
    r"""
    Homogeneous solution

    .. MATH::

        \varphi_q = \tfrac{2}{3}\varphi_h - \tfrac{1}{3}\varphi_\infty\varphi_h
        - \frac{r}{3r_s} + \tfrac{2}{3}F(r),

    with `F` given by :func:`big_f_aux`.
    """
    return (
        2 * phi_ss_h(r, r_s) / 3
        - phi_ss_8(r, r_s) * phi_ss_h(r, r_s) / 3
        - r / (3*r_s)
        + 2 * big_f_aux(r, r_s) / 3
    )

def dphi_ss_i(r,r_s):
    r"""Radial derivative `\varphi_I'` of :func:`phi_ss_i`."""
    return -2/(3*r_s)*(r/r_s + 1 +r_s/r)*log(1-r_s/r) -(3*r_s+2*r)/(3*r*r_s)

def phi_ss_i(r, r_s):
    r"""
    Particular solution of `2\Delta^4\varphi_I = C^2`:

    .. MATH::

        \varphi_I = -\log\frac{r}{r_s} - \frac{r}{3r_s} - \tfrac{2}{3}F(r),

    with `F` given by :func:`big_f_aux`. Hence `\alpha\,\varphi_I` solves
    `2\Delta^4\varphi = \alpha\,C^2`.
    """
    return (
        -log(r / r_s)
        - r / (3 * r_s)
        - 2 * big_f_aux(r, r_s) / 3
    )

