"""Test the microscope inversion separately on public inputs and a fresh stack."""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "solution"))
from probe import recover


def read(root):
    return np.stack([recover(root, i) for i in range(2)])


def check():
    measured = read(ROOT / "environment/assets")
    from shaper import observe, stages

    assert measured.size == 12480
    np.testing.assert_array_equal(measured, stages())
    print("All 12480 recovered cells match the public instrument.")
    with TemporaryDirectory() as work:
        folder = Path(work)
        seed = 482127
        observe(folder, seed=seed)
        alt = read(folder)
        np.testing.assert_array_equal(alt, stages(seed))
        print(
            "All 12480 cells match a second instrument,",
            np.count_nonzero(alt != measured),
            "cells changed.",
        )


if __name__ == "__main__":
    check()
