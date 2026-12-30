"""Exercise only the circular phase scanner on nominal and changed head rolls."""

import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import bench
import numpy as np
import optics
from check_frames import perturb
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "solution"))
from equalizer import unlock


def gap(a, b):
    # A matched anchor fixes the torus origin to identify the permutation.
    # Center each residual interval to minimize the maximum error over
    # the free two-dimensional translation.
    best = np.inf
    for origin in b:
        delta = (a[:, None] - a[0] + origin - b[None] + 540) % 1080 - 540
        rows, cols = linear_sum_assignment(np.linalg.norm(delta, axis=-1))
        best = min(best, np.ptp(delta[rows, cols], axis=0).max() / 2)
    return best


def worst(a, b):
    orders = (b, b[::-1])
    return min(
        max(gap(x, y) for x, y in zip(a, order))
        for order in orders
        if all(len(x) == len(y) for x, y in zip(a, order))
    )


def check(root):
    model = bench.sky(root)
    positions = json.loads((ROOT / "authoring/position.json").read_text())
    jitter = np.random.default_rng(592104)
    errors = []
    relay = optics.retime
    for first, second in [(0, 0), (37.5, 0), (0, 23)]:
        rng = np.random.default_rng(5912378)
        for i, vector in enumerate(positions, 1):
            points = {}
            path = root / f"sky_{i:02d}.png"
            with (
                patch.object(bench, "expose"),
                patch.object(optics, "retime", wraps=relay) as sweep,
            ):
                bench.capture(
                    model,
                    vector,
                    path,
                    rng,
                    roll_change=first,
                    second_change=second if i == 4 else 0,
                    record=points,
                )
            if second and i != 4:
                continue
            cals = points[f"cal_{i:02d}.png"]
            skies = points[path.name]
            noisy = perturb(cals, jitter), perturb(skies, jitter)
            exact = unlock(cals, skies)
            estimated = unlock(*noisy)
            # Inspect the four scanner inputs only after both reconstructions.
            inputs = [call.args[0] for call in sweep.call_args_list]
            references = inputs[1::2], inputs[::2]
            assert max(map(worst, exact, references)) < 1e-8
            errors.append(list(map(worst, estimated, references)))
            print("Changes", first, second, "view", i, "errors", errors[-1])
    assert len(errors) == 17 and np.max(errors) < 1e-5
    print("Worst errors in calibration and sky", np.max(errors, axis=0))


if __name__ == "__main__":
    with TemporaryDirectory() as scratch:
        check(Path(scratch))
