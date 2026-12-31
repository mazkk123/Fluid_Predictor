"""Fluid Predictor: a parallel particle fluid engine with a browser interface."""

__version__ = "2.0.0"

import os as _os

# idle worker threads should sleep between parallel sections instead of spinning
_os.environ.setdefault("OMP_WAIT_POLICY", "PASSIVE")
