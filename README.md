# RMMVGrav

SageMath tools for semi-classical gravity with the Riegert–Mazur–Mottola–Vaulin
effective action of the conformal anomaly: curvature invariants, the Paneitz operator, and the
A-, B-, C- and D-tensors of the anomaly-induced stress-energy tensor, plus analytic
solutions on Schwarzschild and conformally flat backgrounds.

Main reference: E. Mottola, R. Vaulin, *Macroscopic effects of the quantum trace anomaly*,
Phys. Rev. D 74, 064004 (2006). The D-tensor is from E. Mottola, *The Wess-Zumino Action of the
Conformal Anomaly*, [arXiv:2610.36735](https://arxiv.org/abs/2610.36735) (2026).

**Documentation:** <https://joachim-pomper.github.io/RMMVGrav/>, covering the physics background,
a tutorial, implementation details, the API reference and the notebooks. Sources are in [`docs/`](docs);
see [docs/developing.md](docs/developing.md) for building them locally.

## Installation

Requires a working SageMath (tested with 10.7). Install the package into Sage's Python:

```bash
conda activate sage            # or use `sage -pip` for a non-conda Sage
pip install -e ".[test]"
```

## Usage

```python
from rmmvgrav import *
from rmmvgrav.exact_solutions import phi_ss_h, phi_ss_i

geom   = calculateGeometricStruct(g)          # g: a Lorentzian metric on a Sage manifold
cinva  = calculateInvariants(geom)            # C^2, Gauss-Bonnet E, Box R
mv_phi = calculateMVstruct(geom, phi)         # phi: a scalar field on the manifold
E      = calcAtensor(geom, mv_phi, mv_phi)/2 + calcBtensor(geom, mv_phi)
```

The notebooks in [`docs/notebooks/`](docs/notebooks) document the package and reproduce the
checks against the paper.

## Tests

```bash
conda activate sage
pytest -m "not slow"   # quick checks
pytest                 # everything, including the comparison with the paper (several minutes)
sage -t --force-lib src/rmmvgrav/   # docstring examples
```

## License

Copyright (c) 2026 Joachim Pomper

RMMVGrav is released under the [MIT License](LICENSE). The license covers the whole
repository: the package, the tests, the documentation and the notebooks.
