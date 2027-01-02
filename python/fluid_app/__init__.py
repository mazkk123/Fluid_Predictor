"""Fluid Predictor: a parallel particle fluid engine with a browser interface."""

__version__ = "2.0.0"

import os as _os

# idle worker threads should sleep between parallel sections instead of spinning
_os.environ.setdefault("OMP_WAIT_POLICY", "PASSIVE")
# matrix products get much slower when they use every core while another program
# needs one of them, so leave some free. Both must be set before numpy loads
_os.environ.setdefault("OPENBLAS_NUM_THREADS", str(max(1, min(8, (_os.cpu_count() or 2) // 2))))
