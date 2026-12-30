"""View 04 control. Turn camera B, holding the Earth and camera A fixed."""

import json
import sys
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from bench import capture, sky

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "environment/assets"
sys.path.insert(0, str(ROOT / "solution"))
import navigate
import tracker


def check(root):
    model = sky(root)
    vectors = json.loads((ROOT / "authoring/position.json").read_text())
    rng = np.random.default_rng(5912378)
    for n, v in enumerate(vectors[:3], 1):
        capture(model, v, root / f"sky_{n:02d}.png", rng)
    name = root / "sky_04.png"
    first, second = {}, {}
    original = capture(deepcopy(model), vectors[3], name, deepcopy(rng), record=first)
    assert name.read_bytes() == (ASSETS / name.name).read_bytes()
    delta = 23.0
    updated = capture(model, vectors[3], name, rng, record=second, second_change=delta)
    np.testing.assert_array_equal(first[name.name][0], second[name.name][0])
    assert not np.array_equal(first[name.name][1], second[name.name][1])
    assert abs((updated - original - delta + 180) % 360 - 180) < 1.0e-9
    changes = [
        p.name
        for p in root.iterdir()
        if p.read_bytes() != (ASSETS / p.name).read_bytes()
    ]
    assert changes == [name.name]
    # Reconstruct the changed pair using the unchanged Earth observation.
    grid, points = navigate.atlas(ASSETS / "coast.json")
    data = navigate.evidence(ASSETS / "view_04.jpg")[:3]
    lat, lon = navigate.refine(navigate.coarse(grid, *data), points, *data)
    answer = tracker.phase(tracker.index(root), name, lat, lon)
    error = abs((answer - updated + 180) % 360 - 180)
    print(
        "Identical camera A points. Changed files",
        changes,
        "twist shift",
        delta,
        "error",
        error,
    )
    assert error < 0.0001


if __name__ == "__main__":
    with TemporaryDirectory() as work:
        check(Path(work))
