"""Global test setup for doctests in `src` and unit tests in `tests`."""

from __future__ import annotations

from typing import TYPE_CHECKING

import pytest

if TYPE_CHECKING:
    from collections.abc import Generator


# in the root conftest so it also applies to doctests
@pytest.fixture(autouse=True)
def _mpl_test_setup() -> Generator[None]:
    """Switch to agg backend and test style, and close all figures at teardown."""
    # make sure seaborn is imported and did its thing
    import seaborn as sns  # noqa: F401
    from matplotlib import pyplot as plt
    from matplotlib.testing import setup

    setup()
    yield
    plt.close("all")
