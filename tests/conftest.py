from __future__ import annotations

import shutil
from contextlib import ExitStack
from pathlib import Path
from textwrap import dedent
from typing import TYPE_CHECKING, TypedDict, cast

import pytest
from packaging.version import Version

from scanpy_v1_plotting._compat import pkg_version

if TYPE_CHECKING:  # So editors understand that we’re using those fixtures
    import os
    from collections.abc import Generator

    from testing.scanpy._pytest.fixtures import *  # noqa: F403


HERE = Path(__file__).parent


@pytest.fixture(scope="session", autouse=True)
def _manage_log_handlers() -> Generator[None]:
    """Remove handlers from all loggers on session teardown.

    Fixes <https://github.com/scverse/scanpy/issues/1736>.
    See also <https://github.com/pytest-dev/pytest/issues/5502>.
    """
    import logging

    import scanpy as sc

    yield

    loggers = [
        sc.settings._root_logger,
        logging.getLogger(),
        *logging.Logger.manager.loggerDict.values(),
    ]
    for logger in loggers:
        if not isinstance(logger, logging.Logger):
            continue  # loggerDict can contain `logging.Placeholder`s
        for handler in logger.handlers[:]:
            if isinstance(handler, logging.StreamHandler):
                logger.removeHandler(handler)


@pytest.fixture(autouse=True)
def _caplog_adapter(caplog: pytest.LogCaptureFixture) -> Generator[None]:
    """Allow use of scanpy’s logger with caplog."""
    import scanpy as sc

    sc.settings._root_logger.addHandler(caplog.handler)
    yield
    sc.settings._root_logger.removeHandler(caplog.handler)


@pytest.fixture(scope="session")
def data_dir() -> Path:
    return HERE / "_data"


@pytest.fixture(scope="session")
def image_dir() -> Path:
    return HERE / "_images"


class CompareResult(TypedDict):
    rms: float
    expected: str
    actual: str
    diff: str
    tol: int


@pytest.fixture
def check_same_image(cache: pytest.Cache):
    from urllib.parse import quote

    from matplotlib.testing.compare import compare_images

    def check_same_image(
        expected: Path | os.PathLike,
        actual: Path | os.PathLike,
        *,
        tol: int,
        root: Path,
        save: bool = True,
    ) -> None:
        __tracebackhide__ = True

        result = cast(
            "CompareResult | None",
            compare_images(str(expected), str(actual), tol=tol, in_decorator=True),
        )
        if result is None:
            return

        if save:
            d = cache.mkdir("debug")
            for image in ("expected", "actual", "diff"):
                src = Path(result[image])
                dst = d / src.relative_to(root)
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, dst)

        result_urls = {
            k: f"file://{quote(v)}" if isinstance(v, str) else v
            for k, v in result.items()
        }
        msg = dedent(
            """\
            Image files did not match.
            RMS Value:  {rms}
            Expected:   {expected}
            Actual:     {actual}
            Difference: {diff}
            Tolerance:  {tol}
            """
        ).format_map(result_urls)
        raise AssertionError(msg)

    return check_same_image


@pytest.fixture
def plot_cmp(check_same_image, image_dir: Path):
    from matplotlib import pyplot as plt

    def save_and_compare(
        path_str: Path | os.PathLike, *, root: Path | None = None, tol: int = 15
    ):
        __tracebackhide__ = True
        if root is None:
            root = image_dir
        if tol > 25:
            msg = "with this loose of a tolerance, you might as well delete the test"
            raise ValueError(msg)

        mpl_dir = "3.11" if pkg_version("matplotlib") >= Version("3.11") else "3.10"
        base_pth = root / mpl_dir / path_str

        if not base_pth.is_dir():
            base_pth.mkdir()
        expected_pth = base_pth / "expected.png"
        actual_pth = base_pth / "actual.png"
        plt.savefig(actual_pth, dpi=40)
        plt.close()
        if not expected_pth.is_file():
            msg = f"No expected output found at {expected_pth}."
            raise OSError(msg)
        check_same_image(expected_pth, actual_pth, tol=tol, root=root)

    return save_and_compare


@pytest.fixture
def plt():
    from matplotlib import pyplot as plt

    return plt


@pytest.fixture
def exit_stack() -> Generator[ExitStack]:
    with ExitStack() as stack:
        yield stack
