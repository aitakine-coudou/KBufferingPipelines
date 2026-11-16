"""Stage 3 extensions for the astrocyte cell-level validation pipeline.

This package is deliberately read-only with respect to Stage 1 and Stage 2.
"""
from __future__ import annotations

import numpy as np

# Compatibility with NumPy versions predating np.trapezoid.
if not hasattr(np, "trapezoid"):
    np.trapezoid = np.trapz  # type: ignore[attr-defined]

__version__ = "3.0.0"
