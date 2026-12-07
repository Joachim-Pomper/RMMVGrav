# Installation

RMMVgrav is a pure-Python package that runs **inside SageMath**. You therefore need a working
SageMath installation first; the package itself is then installed into Sage's Python.

## 1. Get SageMath

The package is tested with SageMath 10.7. The simplest route on Linux and macOS is conda
(or mamba) with the conda-forge channel:

```bash
conda create -n sage -c conda-forge sage python=3.11
conda activate sage
```

Other options (binary installers, building from source, Windows via WSL) are described in the
[SageMath installation guide](https://doc.sagemath.org/html/en/installation/).

## 2. Install RMMVgrav

Clone the repository and install it in *editable* mode, so that changes to the source code take
effect without reinstalling:

```bash
git clone https://github.com/Joachim-Pomper/RMMVGrav.git
cd RMMVGrav
conda activate sage
pip install -e ".[test]"        # [test] also installs pytest
```

If your Sage was not installed with conda, use Sage's own pip instead: `sage -pip install -e ".[test]"`.

SageMath is deliberately **not** listed as a dependency of the package, because pip cannot install
it. Make sure you run `pip` from the environment that contains Sage.

## 3. Check the installation

```bash
python -c "import rmmvgrav; print(rmmvgrav.__version__)"
```

In a Sage session or a Jupyter notebook using the *SageMath* kernel:

```python
from rmmvgrav import *
from rmmvgrav.exact_solutions import *
```
