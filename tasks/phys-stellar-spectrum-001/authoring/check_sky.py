"""Independent checks of projection matching, moment indexing and shutter recovery."""

import sys
from pathlib import Path

import deflectors
import numpy as np
import project

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "solution"))
from curvature import P, R, S, moments
from motion import reconstruct
from registration import register
from surface_scan import surface


def check_profiles(counts, grid):
    # Evaluate a sample of the accelerated moment index by direct projection.
    rng = np.random.default_rng(921)
    for plane in counts[::4]:
        raw = moments(plane, grid)
        for i in range(24):
            a, b = rng.integers(1, P), rng.integers(35)
            m = rng.integers(P)
            v = (R - grid[b, S, 1]) % P
            if i % 4:
                q = (S - grid[b, v, 0] - a * v**2 + m * v) % P
                index = (b * (P - 1) + a - 1) * P + m
            else:
                q = v
                index = 35 * (P - 1) * P + b
            h = np.bincount(q, weights=plane.ravel(), minlength=P).astype(np.int64)
            for k, values in enumerate(raw[1:], 1):
                assert h @ (np.arange(P) ** k % P) % P == values[index]
    print("Direct projections match the accelerated moment index")


if __name__ == "__main__":
    sources = project.sky()
    clock = (-14, -5, -1, 0, 2, 11, 14)
    frames = project.project(sources, ticks=clock)
    grid = surface(Path(__file__).resolve().parents[1] / "environment" / "assets")
    check_profiles(frames, grid)
    fitted = register(frames, grid)
    assert np.array_equal(grid, deflectors.maps(project.MOUNT))
    assert tuple(fitted[2]) == clock
    assert reconstruct(fitted) == sorted(sources.tolist())
    print("Alternative shutter times and all 2500 sources recovered")
