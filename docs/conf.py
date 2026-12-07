"""Sphinx configuration for the RMMVgrav documentation.

Build locally with::

    pip install -r docs/requirements.txt
    sphinx-build -b html docs docs/_build/html

SageMath is *not* needed to build the docs: the API reference is generated with
``sage`` mocked out, and the notebooks are rendered from their saved outputs.
"""

import re
import sys
from pathlib import Path

DOCS = Path(__file__).resolve().parent
ROOT = DOCS.parent
sys.path.insert(0, str(ROOT / "src"))

# -- Project information -------------------------------------------------------
project = "RMMVgrav"
author = "Joachim Pomper"
copyright = "2026, Joachim Pomper"
release = re.search(
    r'__version__ = "([^"]+)"', (ROOT / "src" / "rmmvgrav" / "__init__.py").read_text()
).group(1)
version = release

# -- General configuration -----------------------------------------------------
extensions = [
    "myst_nb",
    "sphinx.ext.autodoc",
    "sphinx.ext.mathjax",
    "sphinx.ext.viewcode",
    "sphinxcontrib.bibtex",
]
exclude_patterns = ["_build", "**/.ipynb_checkpoints", "requirements.txt"]

# Sage-style docstrings write inline maths as `x^2` (the default role is math).
default_role = "math"

# One shared bibliography (docs/references.bib), numbered in order of first citation.
bibtex_bibfiles = ["references.bib"]
bibtex_default_style = "unsrt"

# Markdown (MyST) pages and notebook markdown cells
myst_enable_extensions = ["dollarmath", "amsmath", "colon_fence", "deflist"]
myst_heading_anchors = 3

# Notebooks are shown with their saved outputs; executing them needs a Sage kernel.
nb_execution_mode = "off"

# The package imports from sage.all; mock it so autodoc works without SageMath.
autodoc_mock_imports = ["sage"]
autodoc_member_order = "bysource"
autodoc_default_options = {"members": True}

# -- HTML output ---------------------------------------------------------------
html_theme = "furo"
html_title = f"RMMVgrav {release}"
html_static_path = ["_static"]
html_css_files = ["custom.css"]
