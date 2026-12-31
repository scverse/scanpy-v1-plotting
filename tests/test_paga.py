from __future__ import annotations

from functools import partial
from importlib.util import find_spec
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
import pytest
import scanpy as sc
from matplotlib import colormaps
from matplotlib import pyplot as plt
from packaging.version import Version
from scipy import sparse
from testing.scanpy._helpers.data import pbmc3k_processed, pbmc68k_reduced
from testing.scanpy._pytest import needs

import scanpy_v1_plotting as pl
from scanpy_v1_plotting._compat import pkg_version

if TYPE_CHECKING:
    from typing import Literal


pytestmark = [needs.igraph]


SKIP_IF_OLD_IGRAPH = pytest.mark.skipif(
    not find_spec("igraph") or pkg_version("igraph") < Version("1"),
    reason="igraph 0.x has different RNG behavior",
)


@pytest.fixture(scope="module", params=["dense", "sparse"])
def pbmc_session(request: pytest.FixtureRequest) -> sc.AnnData:
    pbmc = pbmc68k_reduced()
    pbmc.obs["cool_feature"] = pbmc[:, "CST3"].X.squeeze().copy()
    if request.param == "sparse":
        pbmc.X = pbmc.raw.X.tocsr()
    sc.tl.paga(pbmc, groups="bulk_labels")
    assert not pbmc.obs["cool_feature"].isna().all()
    return pbmc


@pytest.fixture
def pbmc(pbmc_session):
    return pbmc_session.copy()


@SKIP_IF_OLD_IGRAPH
@pytest.mark.parametrize(
    ("test_id", "func"),
    [
        ("", pl.paga),
        ("continuous", partial(pl.paga, color="CST3")),
        ("continuous_obs", partial(pl.paga, color="cool_feature")),
        ("continuous_multiple", partial(pl.paga, color=["CST3", "GATA2"])),
        ("compare", partial(pl.paga_compare, legend_fontoutline=2)),
        pytest.param(
            "compare_continuous",
            partial(pl.paga_compare, color="CST3", legend_fontsize=5),
            marks=pytest.mark.xfail(reason="expects .uns['paga']['pos']"),
        ),
        (
            "compare_pca",
            partial(pl.paga_compare, basis="X_pca", legend_fontweight="normal"),
        ),
    ],
)
def test_paga_plots(plot_cmp, pbmc, test_id, func):
    common = dict(threshold=0.5, max_edge_width=1.0, random_state=0, show=False)

    func(pbmc, **common)
    plot_cmp(f"paga_{test_id}" if test_id else "paga")


@SKIP_IF_OLD_IGRAPH
def test_paga_pie(plot_cmp, pbmc) -> None:
    colors = {
        c: {colormaps["Set1"](i): 0.33 for i in range(3)}
        for c in pbmc.obs["bulk_labels"].cat.categories
    }
    colors["Dendritic"] = {colormaps["Set2"](i): 0.25 for i in range(4)}

    pl.paga(pbmc, color=colors, colorbar=False, show=False)
    plot_cmp("paga_pie")


@SKIP_IF_OLD_IGRAPH
@pytest.mark.parametrize(("ncols", "expected_shape"), [(1, (3, 1)), (2, (2, 2))])
def test_paga_ncols(pbmc, ncols, expected_shape) -> None:
    axs = pl.paga(
        pbmc,
        color=["CST3", "GATA2", "cool_feature"],
        ncols=ncols,
        show=False,
    )

    assert len(axs) == 3
    assert axs[0].get_subplotspec().get_gridspec().get_geometry() == expected_shape
    plt.close(axs[0].figure)


@pytest.mark.parametrize(
    ("kwargs", "exc_cls", "match"),
    [
        *(
            pytest.param(
                dict(ncols=ncols),
                ValueError,
                r"ncols.*positive integer",
                id=f"ncols={ncols}",
            )
            for ncols in [0, -1, True, 1.5]
        ),
        pytest.param(
            dict(color="degree_dashed"),
            NotImplementedError,
            r"degree_dashed.*dashed_edges",
            id="degree_dashed-no-dashed_edges",
        ),
    ],
)
def test_paga_rejects_invalid(
    pbmc_session, kwargs, exc_cls: type[Exception], match: str
) -> None:
    with pytest.raises(exc_cls, match=match):
        pl.paga(pbmc_session, add_pos=False, show=False, **kwargs)
    plt.close("all")


def test_paga_ncols_rejects_ax() -> None:
    fig, ax = plt.subplots()
    with pytest.raises(ValueError, match="Cannot specify `ncols`"):
        pl.paga(None, ncols=2, ax=ax)
    plt.close(fig)


@SKIP_IF_OLD_IGRAPH
def test_paga_ncols_custom_colorbar(pbmc) -> None:
    cax_fig, cax = plt.subplots()
    ax = pl.paga(pbmc, color="CST3", ncols=1, cax=cax, show=False)

    assert ax.figure is not cax_fig
    plt.close(ax.figure)
    plt.close(cax_fig)


@pytest.mark.parametrize("mixed", [False, True], ids=["str", "mixed"])
def test_paga_root_by_name(pbmc_session, *, mixed: bool) -> None:
    def pos(root):
        adata = pbmc_session.copy()
        pl.paga(adata, layout="rt", root=root, plot=False)
        return adata.uns["paga"]["pos"]

    name = pbmc_session.obs["bulk_labels"].cat.categories[3]
    root, root_idx = ([name, 0], [3, 0]) if mixed else (name, 3)
    np.testing.assert_array_equal(pos(root), pos(root_idx))


def test_paga_path(plot_cmp, pbmc) -> None:
    pbmc.uns["iroot"] = 0
    sc.tl.dpt(pbmc)
    pl.paga_path(
        pbmc,
        nodes=["Dendritic"],
        keys=["HES4", "SRM", "CSTB"],
        show=False,
    )
    plot_cmp("paga_path")


@pytest.mark.parametrize("n_avg", [1, 2])
def test_paga_path_single_key(n_avg: int) -> None:
    adata = sc.AnnData(np.array([[3.0], [1.0], [2.0]]))
    adata.var_names = ["gene"]
    adata.obs["group"] = pd.Categorical(["a"] * 3)
    adata.obs["dpt_pseudotime"] = [1.0, 0.0, 0.5]

    ax, data = pl.paga_path(
        adata,
        nodes=["a"],
        keys=["gene"],
        groups_key="group",
        n_avg=n_avg,
        return_data=True,
        show=False,
    )
    expected = [1, 2, 3] if n_avg == 1 else [1.5, 2.5]
    np.testing.assert_array_equal(ax.images[0].get_array(), [expected])
    np.testing.assert_array_equal(data["gene"], expected)
    np.testing.assert_array_equal(data["distance"], (np.array(expected) - 1) / 2)


def test_paga_compare(plot_cmp):
    # Tests that https://github.com/scverse/scanpy/issues/1887 is fixed
    pbmc = pbmc3k_processed()
    sc.tl.paga(pbmc, groups="louvain")

    pl.paga_compare(pbmc, basis="umap", show=False)

    plot_cmp("paga_compare_pbmc3k")


def test_paga_cax() -> None:
    # Tests that https://github.com/scverse/scanpy/issues/4318 is fixed
    rng = np.random.default_rng(0)
    adata = sc.AnnData(rng.random((80, 20)))
    adata.obs["group"] = pd.Categorical(rng.choice(["a", "b", "c", "d", "e"], 80))

    k = 5
    rows = np.array([0, 1, 1, 2, 2, 3, 3, 4, 4, 0])
    cols = np.array([1, 0, 2, 1, 3, 2, 4, 3, 0, 4])
    connectivities = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(k, k))
    adata.uns["paga"] = {
        "groups": "group",
        "connectivities": connectivities,
        "connectivities_tree": connectivities.copy(),
    }
    pos = rng.random((k, 2))

    # a single `cax` works for a single colorbar
    _, cax = plt.subplots()
    pl.paga(adata, color=adata.var_names[0], cax=cax, pos=pos, show=False)

    # a single `cax` with multiple colorbars raises a clear error
    _, cax = plt.subplots()
    with pytest.raises(ValueError, match="sequence of axes"):
        pl.paga(adata, color=adata.var_names[:2].tolist(), cax=cax, pos=pos, show=False)


@pytest.mark.parametrize("rng_arg", ["rng", "random_state"])
def test_paga_positions_reproducible(
    subtests: pytest.Subtests, rng_arg: Literal["rng", "random_state"]
) -> None:
    """Check exact reproducibility and effect of random_state on paga positions."""
    # https://github.com/scverse/scanpy/issues/1859
    pbmc = pbmc68k_reduced()
    sc.tl.paga(pbmc, "bulk_labels")

    a = pbmc.copy()
    b = pbmc.copy()
    c = pbmc.copy()

    pl.paga(a, show=False, **{rng_arg: 42})
    pl.paga(b, show=False, **{rng_arg: 42})
    pl.paga(c, show=False, **{rng_arg: 13})

    with subtests.test("reproducible"):
        np.testing.assert_array_equal(a.uns["paga"]["pos"], b.uns["paga"]["pos"])
    with subtests.test("different positions"):
        assert a.uns["paga"]["pos"].tolist() != c.uns["paga"]["pos"].tolist()


@pytest.mark.parametrize(
    "layout",
    [
        pytest.param("fa", marks=needs.fa2),
        pytest.param("fr", marks=needs.igraph),
    ],
)
def test_umap_init_paga(layout):
    """`pl.paga` stores positions that `sc.tl.umap(init_pos="paga")` uses."""
    pbmc = pbmc68k_reduced()[:100, :].copy()
    sc.tl.paga(pbmc)
    pl.paga(pbmc, layout=layout, show=False)
    sc.tl.umap(pbmc, init_pos="paga")
