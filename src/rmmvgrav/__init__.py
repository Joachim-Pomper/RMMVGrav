# Copyright (C) 2026 Joachim Pomper
# SPDX-License-Identifier: MIT
"""RMMVGrav: SageMath tools for the Riegert-Mazur-Mottola-Vaulin effective
action of the conformal anomaly (semi-classical gravity).

Typical use inside a Sage session or notebook::

    from rmmvgrav import *

    geom   = calculateGeometricStruct(g)
    cinva  = calculateInvariants(geom)
    mv_phi = calculateMVstruct(geom, phi)
    A      = calcAtensor(geom, mv_phi, mv_phi)
"""

__version__ = "0.1.0"

from .progress import DiscreteProgressBar
from .geometry import calculateGeometricStruct, calculateInvariants
from .vacuum import calculateMVstruct, paneitz4, dilatationCurrent, currentK
from .stress_tensors import (
    calcATerms, calcAtensor,
    calcBTerms, calcBtensor,
    calcCTerms, calcCtensor,
    calcDTerms, calcDtensor,
)

__all__ = [
    "DiscreteProgressBar",
    "calculateGeometricStruct", "calculateInvariants",
    "calculateMVstruct", "paneitz4", "dilatationCurrent", "currentK",
    "calcATerms", "calcAtensor",
    "calcBTerms", "calcBtensor",
    "calcCTerms", "calcCtensor",
    "calcDTerms", "calcDtensor",
]
