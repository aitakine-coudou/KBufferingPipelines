from __future__ import annotations

import numpy as np


if not hasattr(np, "trapezoid"):
    np.trapezoid = np.trapz

__version__ = "1.1.0"

