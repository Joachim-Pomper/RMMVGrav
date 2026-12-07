# Development

## Running the tests

The tests need SageMath; run them from the environment with Sage and RMMVgrav installed
(see {doc}`installation`).

```bash
pytest -m "not slow"           # ~20 s: Schwarzschild solutions, regression tests
pytest                         # + ~5 min: traces, conservation laws, comparison with the paper
sage -t --force-lib src/rmmvgrav/    # the examples in the docstrings (~2 min)
```

| File | What it checks |
|---|---|
| `tests/test_schwarzschild.py` | Curvature invariants of Schwarzschild; the exact static solutions solve the auxiliary-field equation; the explicit derivatives; the Wronskian of the fundamental system; fields with vanishing derivatives. |
| `tests/test_paper_consistency.py` (slow) | Traces and divergences of $A$, $B$ and $C$ on a general static, spherically symmetric metric; components of the E-tensor against {cite:p}`MottolaVaulin2006`. |
| docstrings (`sage -t`) | Every example shown in the {doc}`api`. |

The F-tensor comparison with {cite:p}`MottolaVaulin2006` is not part of the tests: it differs from the paper by a term
that is most likely a typo in the paper (see the
{doc}`consistency notebook <notebooks/consistency_checks_with_paper>`).

## Writing code for the package

- The package consists of plain `.py` files, so the Sage preparser does **not** run on them. Write
  rational coefficients as `Integer(1)/3` (not `1/3`, which is a float), powers as `**` (not `^`),
  and import what you need from `sage.all`.
- Give new long-running functions a `verbose=True` argument and use `DiscreteProgressBar(...,
  enabled=verbose)`.
- Name results through `rmmvgrav._naming.named(obj, latex_name)`, not `obj.set_name(...)` (see
  {doc}`implementation`).
- Add an `EXAMPLES::` block to the docstring of every public function; it appears in the
  {doc}`api` and is tested by `sage -t`.

## Building the documentation

The documentation is built with [Sphinx](https://www.sphinx-doc.org) and
[MyST-NB](https://myst-nb.readthedocs.io). Building it does **not** require SageMath:

```bash
python -m venv .venv-docs && source .venv-docs/bin/activate
pip install -r docs/requirements.txt
sphinx-build -b html docs docs/_build/html
```

Then open `docs/_build/html/index.html` in a browser.

- The pages are Markdown files in `docs/`; maths is written as `$...$` and `$$...$$`.
- The notebooks live in `docs/notebooks/` and are shown **with their saved outputs**;
  they are not re-executed. Save a notebook *after running it* before committing, otherwise its
  page will show no output.
- The {doc}`notebooks/tutorial` is a notebook too, `docs/notebooks/tutorial.ipynb`. After changing it, run it with the
  SageMath kernel (*Restart & Run All*) and save it, so the page shows the new outputs.
- To publish a new notebook, add it to the table and the `toctree` in `docs/notebooks.md`.

## Publishing on GitHub Pages

The workflow `.github/workflows/docs.yml` builds the documentation on every push and deploys it
to GitHub Pages from the `main` branch. One-time setup on GitHub:
*Settings → Pages → Build and deployment → Source: **GitHub Actions***.

The site is then available at <https://joachim-pomper.github.io/RMMVGrav/>.
