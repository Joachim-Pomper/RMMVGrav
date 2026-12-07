# Copyright (C) 2026 Joachim Pomper
# SPDX-License-Identifier: MIT
"""Internal helper for attaching LaTeX names to SageMath objects."""


def named(obj, latex_name):
    r"""
    Return ``obj`` with its LaTeX name set to ``latex_name``.

    SageMath returns a shared, immutable zero when a result vanishes identically
    (for example `\Box\varphi` for a harmonic field), and immutable objects cannot be
    renamed. In that case a mutable copy is named and returned instead, so the
    shared zero is never modified. Mutable objects are renamed in place.

    EXAMPLES::

        sage: from rmmvgrav._naming import named
        sage: M = Manifold(2, 'M')
        sage: X.<x,y> = M.chart()
        sage: zero = M.zero_scalar_field()
        sage: z = named(zero, r'\zeta')
        sage: latex(z), z.is_immutable(), z is zero
        (\zeta, False, False)
    """
    if obj.is_immutable():
        obj = obj.copy()
    obj.set_name(latex_name=latex_name)
    return obj
