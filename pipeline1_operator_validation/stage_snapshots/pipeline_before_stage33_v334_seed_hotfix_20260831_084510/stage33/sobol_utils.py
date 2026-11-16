"""Utilities for nested independently scrambled Sobol designs."""

from __future__ import annotations

import math
import numpy as np


def draw_base2(engine, n: int) -> np.ndarray:
    """Draw exactly *n* Sobol points using ``random_base2``.

    ``n`` must be a positive power of two. Identity and biological-anchor
    points are appended outside this design and are not counted as Sobol draws.
    """
    n = int(n)
    if n <= 0 or (n & (n - 1)) != 0:
        raise ValueError(f"Sobol draw size must be a positive power of two; received {n}")
    m = int(math.log2(n))
    return engine.random_base2(m=m)


def independent_scramble_seeds(master_seed: int, n_scrambles: int) -> list[int]:
    """Return reproducible independent seeds for replicate Sobol scrambles."""
    if int(n_scrambles) < 1:
        raise ValueError("n_scrambles must be at least one")
    ss = np.random.SeedSequence(int(master_seed))
    return [int(child.generate_state(1, dtype=np.uint32)[0]) for child in ss.spawn(int(n_scrambles))]
