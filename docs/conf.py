# Configuration file for the Sphinx documentation builder.
# `scverse_doc` sets the theme and shared defaults, see https://scverse-doc.readthedocs.io
# For the full list of options, see https://www.sphinx-doc.org/page/usage/configuration.html

from datetime import datetime
from importlib.metadata import metadata

from scverse_doc.config import DEFAULTS
from scverse_doc.registry import intersphinx

# NOTE: If you installed your project in editable mode, this might be stale.
#       If this is the case, reinstall it to refresh the metadata
info = metadata("scanpy-v1-plotting")
project = info["Name"]
author = info["Author"]
copyright = f"{datetime.now():%Y}, {author}."
version = release = info["Version"]
urls = dict(pu.split(", ") for pu in info.get_all("Project-URL"))
source_repository = urls["Source"]

extensions = [
    "scverse_doc",
    "scverse_misc.sphinx_ext",
    "sphinx_exec_jupyter",
    "sphinxcontrib.bibtex",
    "sphinx_autodoc_typehints",
    "IPython.sphinxext.ipython_console_highlighting",
]

myst_enable_extensions = [*DEFAULTS.myst_enable_extensions, "substitution"]
myst_substitutions = {
    "requires_python": info["Requires-Python"],
}

bibtex_bibfiles = ["references.bib"]
typehints_defaults = "braces"
always_use_bars_union = (
    True  # use `|` instead of `Union` in types even when building with Python ≤3.14
)

# `exec-jupyter` runs through myst-nb, which `scverse_doc` defaults to not executing anything
nb_execution_mode = "cache"
nb_execution_timeout = 120
# same as scanpy’s, minus the holoviews parts
exec_jupyter_code = r"""
# setup notebook backend
import matplotlib
matplotlib.use("module://matplotlib_inline.backend_inline")
# kernels are forked from this process, and GNU OpenMP (numba’s default on Linux) isn’t fork-safe
import numba
numba.config.THREADING_LAYER = "forksafe"
# import all slow optional imports before running code
import scanpy, umap, seaborn, sklearn.metrics, pynndescent, networkx
del scanpy, umap, seaborn, sklearn, pynndescent, networkx, matplotlib, numba
# make warnings in executed examples fail like they do in doctests
import warnings
warnings.simplefilter("error")
# seaborn≤0.13.2 passes `vert` to matplotlib (same filter as in pyproject.toml)
warnings.filterwarnings("ignore", r"vert.*bool was deprecated", module="seaborn")
# anndata≤0.13.4 accesses options deprecated in pandas 3.1 (same filter as in pyproject.toml)
warnings.filterwarnings("ignore", r"The '(future\.infer_string|mode\.chained_assignment)' option is deprecated")
# examples call `.obs_names_make_unique()` right after loading
warnings.filterwarnings("ignore", r"Observation names are not unique", UserWarning)
"""

html_static_path = ["_static"]
html_css_files = ["css/custom.css"]

intersphinx_mapping = intersphinx() | dict(
    cycler=("https://matplotlib.org/cycler/", None),
    networkx=("https://networkx.org/documentation/stable/", None),
    palantir=("https://palantir.readthedocs.io/en/stable/", None),
    seaborn=("https://seaborn.pydata.org/", None),
)

nitpick_ignore = [
    # https://github.com/mwaskom/seaborn/issues/1810
    ("py:class", "seaborn.matrix.ClusterGrid"),
    # private (`DensityNorm` is a `type` alias, unexpanded in class attribute annotations)
    ("py:class", "DensityNorm"),
    ("py:class", "scanpy_v1_plotting._AxesSubplot"),
    ("py:class", "scanpy_v1_plotting._compat.Default"),
]

xref_overrides = {
    # If building the documentation fails because a type annotation links to a private path
    # (e.g. `igraph._igraph.GraphBase`), map it to the documented name here.
    # For a missing link that can’t be fixed this way, add it to `nitpick_ignore` instead.
    #     "igraph._igraph.GraphBase": "igraph.GraphBase",
}
