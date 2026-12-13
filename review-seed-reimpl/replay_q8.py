"""Run the original Q8 assertions using SU(2) centre parity to reuse evaluations."""
import runpy
from pathlib import Path
import sys

import numpy as np

source = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(source.parent.parent))
import refnet

evaluate = refnet.psi_eval
cached_grid = None


def psi_eval(torus, labels, channels, grid):
    global cached_grid
    if cached_grid is None:
        free = [ell for ell in range(torus.E) if ell not in torus.tree]
        powers = np.array([8 ** i for i in range(len(free))], dtype=np.int64)
        rows = np.arange(len(grid))
        assert len(rows) == 8 ** len(free)
        center_bits = (rows[:, None] // powers) % 2
        representatives, inverse = np.unique(rows - center_bits @ powers, return_inverse=True)
        signs = np.ones((len(rows), torus.E))
        signs[:, free] -= 2 * center_bits
        # Confirm actual data layout even if the group or grid order changes.
        assert np.array_equal(grid, signs[:, :, None, None] * grid[representatives[inverse]])
        cached_grid = grid, grid[representatives], inverse, center_bits, free
    reference_grid, reduced, inverse, center_bits, free = cached_grid
    assert grid is reference_grid
    parity = center_bits @ np.asarray(labels)[free] % 2
    return (1 - 2 * parity) * evaluate(torus, labels, channels, reduced)[inverse]


refnet.psi_eval = psi_eval
runpy.run_path(str(source), run_name="__main__")
