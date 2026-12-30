"""Check the calibration and all individual recovered points against the instrument.

This is an author-side diagnostic. The numerical inverse is run on public inputs
before loading the installation record and camera orientations for comparison.
"""

import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "environment/assets"
sys.path.insert(0, str(ROOT / "solution"))
from events import groups
from relay import recover


def gap(x, y):
    best = np.inf
    for first in y:
        delta = (x[:, None] - x[0] + first - y[None] + 540) % 1080 - 540
        i, j = linear_sum_assignment(np.linalg.norm(delta, axis=-1))
        best = min(best, np.max(np.abs(delta[i, j])))
    return best


def check():
    links = json.loads((ASSETS / "panel.json").read_text())
    found = [recover(ASSETS, arm, np.array(rows)) for arm, rows in enumerate(links)]
    measured = {
        path.name: groups(path)
        for path in sorted(ASSETS.glob("*.png"))
        if path.name.startswith(("cal_", "sky_"))
    }

    from bench import capture, sky
    from relay_optics import relay_setup

    for i, (transfer, order) in enumerate(found):
        h, wiring, _, schedule = relay_setup(i)
        assert np.array_equal(wiring, links[i])
        assert np.array_equal(
            np.sort(schedule[order], axis=1), np.arange(8).reshape(4, 2)
        )
        ratio = np.linalg.solve(transfer, h)
        diag = np.diag(ratio)
        err = np.linalg.norm(ratio - np.diag(diag / abs(diag))) / np.sqrt(len(h))
        print("Arm", i, "matched 4 complementary pairs, relative inverse error", err)
        assert err < 0.001
    vectors = json.loads((ROOT / "authoring/position.json").read_text())
    rng = np.random.default_rng(5912378)
    expected = {}
    with TemporaryDirectory() as scratch:
        base = Path(scratch)
        setup = sky(base)
        for i, v in enumerate(vectors, 1):
            capture(setup, v, base / f"sky_{i:02d}.png", rng, record=expected)
    assert len(measured) == 16 and set(measured) == set(expected)
    count, worst = 0, 0.0
    for name, points in measured.items():
        record = expected[name]
        candidates = []
        for match in (record, record[::-1]):
            if all(len(x) == len(y) for x, y in zip(points, match)):
                candidates.append(max(gap(x, y) for x, y in zip(points, match)))
        assert sum(d < 0.001 for d in candidates) == 1
        count += sum(len(x) for x in points)
        worst = max(worst, min(candidates))
        print(name, "maximum coordinate difference", min(candidates))
    print(
        "Recovered", count, "events in", 2 * len(measured), "groups, worst", worst, "px"
    )


if __name__ == "__main__":
    check()
