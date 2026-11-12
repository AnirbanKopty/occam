"""Shared test helpers.

``twodet``: the patched PyCBC fork's ``matchedfilter_twodet.py``, loaded as
``pycbc.filter.matchedfilter_twodet`` on top of the stock PyCBC in this environment. The path is taken from
``OCCAM_TWODET_PATH`` (the fork's root or the file itself); default: ``~/Codes/Python/GW/pkgs/pycbc``. Tests that
need it are skipped when it is not found.
"""
import importlib.util
import os
import sys
from pathlib import Path

import pytest

TWODET_MODULE = "pycbc.filter.matchedfilter_twodet"
TWODET_RELPATH = Path("pycbc", "filter", "matchedfilter_twodet.py")
TWODET_DEFAULT_ROOT = Path.home() / "Codes" / "Python" / "GW" / "pkgs" / "pycbc"


def load_twodet():
    """Return the fork's twodet module (registered in ``sys.modules``), or None if the file is not found."""
    if TWODET_MODULE in sys.modules:
        return sys.modules[TWODET_MODULE]
    path = Path(os.environ.get("OCCAM_TWODET_PATH", TWODET_DEFAULT_ROOT)).expanduser()
    if path.is_dir():
        path = path / TWODET_RELPATH
    if not path.is_file():
        return None

    import pycbc.filter  # noqa: F401  (parent package of the relative import inside the module)

    spec = importlib.util.spec_from_file_location(TWODET_MODULE, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[TWODET_MODULE] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="session")
def twodet():
    module = load_twodet()
    if module is None:
        pytest.skip("patched matchedfilter_twodet.py not found (set OCCAM_TWODET_PATH)")
    return module
