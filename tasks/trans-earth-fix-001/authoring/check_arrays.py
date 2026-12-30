"""Check receiver ordering using images, then compare with the installation record."""

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "solution"))
from events import blocks, complete, demix, layout
from wiring import identify


def check():
    root = ROOT / "environment/assets"
    coords = np.array(json.loads((root / "array.json").read_text()))
    found = layout(root)
    assert np.array_equal(np.sort(found, axis=1), coords)
    for grid in coords:
        dist = abs(grid[:, None] - grid)
        multiplicity = np.bincount(dist.ravel())[dist] // 2
        np.fill_diagonal(multiplicity, 0)
        rows = np.unique(np.sort(multiplicity), axis=0)
        print("Distinct station signatures", len(rows))
        assert len(rows) == 240

    # Cross-check under a new pair of receiver permutations. Apply the same
    # change to all images and keep each 2 x 2 receiver block together.
    rng = np.random.default_rng(683715)
    p, q = (rng.permutation(240) for _ in range(2))
    left, right = [], []
    for path in sorted(root.glob("*.png")):
        data = blocks(path)[p][:, q]
        for field in demix(data):
            fit = complete(field, path.name.startswith("cal_"))
            a, s, b = np.linalg.svd(fit, full_matrices=False)
            r = (s > 1).sum()
            left.append(a[:, :r])
            right.append(b[:r].T)
    reordered = np.array([identify(left, coords[0]), identify(right, coords[1])])
    assert np.array_equal(reordered, np.stack([found[0, p], found[1, q]]))
    # Only now load the original wiring record.
    from bench import array_layout

    actual = array_layout()
    print("Recovered station locations", np.sum(found == actual), "of", actual.size)
    assert np.array_equal(found, actual)


if __name__ == "__main__":
    check()
