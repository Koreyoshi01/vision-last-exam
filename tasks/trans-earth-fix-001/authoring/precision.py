"""Perturb the radius estimator without changing the images, scale or labels."""

import json
import sys
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "solution"))
import earth_decode
from navigate import limb_fit

SETTINGS = list(product([45, 51, 55, 60], [0.80, 0.85, 0.90]))


def estimates(path):
    # Match the arithmetic and subpixel interpolation of the reference.
    b, g, r = earth_decode.image(path).astype(np.float32).transpose(2, 0, 1)
    level = (b + g + r) / 3
    y, x = np.where(level > 10)
    start = (x.mean(), y.mean())
    radius = np.sqrt(len(x) / np.pi)
    return np.array([limb_fit(level, start, radius, t, q)[1] for t, q in SETTINGS])


if __name__ == "__main__":
    gt = json.loads((ROOT / "tests/gt.json").read_text())
    cal = estimates(ROOT / "authoring/calibration.jpg")
    radii = np.array(
        [estimates(ROOT / "environment/assets" / (k + ".jpg")) for k in gt]
    )
    prediction = 632246036 / radii
    measured = np.array([s["range_km"] for s in gt.values()])[:, None]
    errors = 100 * np.abs(prediction / measured - 1)
    for (t, q), r, worst in zip(SETTINGS, cal, errors.max(0)):
        print(f"cut={t} quantile={q:.2f} anchor={r:.4f} max_range_error={worst:.6f}%")
    print(
        "settings passing all 8",
        int((errors.max(0) <= 0.25).sum()),
        "of",
        len(SETTINGS),
    )
    assert np.max(np.abs(cal - 435)) <= 1.0
    assert np.max(errors[:, SETTINGS.index((60, 0.85))]) <= 0.25
