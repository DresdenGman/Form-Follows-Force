"""Make the repository root importable without an installed package."""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

# scikit-image 0.26 writes NumPy array shapes in a way NumPy 2.5 warns about.
# The warning is inside marching cubes, not in this package.
warnings.filterwarnings(
    "ignore",
    message=r"Setting the shape on a NumPy array has been deprecated",
    category=DeprecationWarning,
)


def pytest_configure(config):
    config.addinivalue_line(
        "filterwarnings",
        "ignore:Setting the shape on a NumPy array has been deprecated:DeprecationWarning",
    )

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
