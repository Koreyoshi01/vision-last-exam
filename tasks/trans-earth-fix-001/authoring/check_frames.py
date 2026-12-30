"""Check whether the recovered pose survives perturbations and arbitrary field origins."""

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "environment/assets"
sys.path.insert(0, str(ROOT / "solution"))
from events import groups
from navigate import atlas, coarse, evidence, refine
from tracker import index, solve_groups, twist


def perturb(sets, rng):
    result = []
    for points in sets:
        origin = rng.uniform(0, 1080, (1, 2))
        error = rng.uniform(-1e-6, 1e-6, points.shape)
        result.append(rng.permutation((points + origin + error) % 1080))
    return result[:: rng.choice([-1, 1])]


def experiment():
    rng = np.random.default_rng(592104)
    catalog = index(ASSETS)
    grid, points = atlas(ASSETS / "coast.json")
    result = {}
    for picture in sorted(ASSETS.glob("view_*.jpg")):
        field = picture.stem[-2:]
        data = evidence(picture)[:3]
        lat, _ = refine(coarse(grid, *data), points, *data)
        source = [
            perturb(groups(ASSETS / f"{kind}_{field}.png"), rng)
            for kind in ("cal", "sky")
        ]
        a, b = solve_groups(catalog, *source)
        n = np.cross(a[2], b[2])
        n /= np.linalg.norm(n)
        if np.sign(n[2]) != np.sign(lat):
            a, b = b, a
            n = -n
        angle = twist(a, b, n)
        result[picture.stem] = (n, angle)
        print("Recovered", picture.stem)
    return result


def check():
    results = experiment()
    positions = json.loads((ROOT / "authoring/position.json").read_text())
    truth = json.loads((ROOT / "tests/gt.json").read_text())
    errors = []
    for i, pos in enumerate(positions, 1):
        key = f"view_{i:02d}"
        n, angle = results[key]
        normal_error = np.degrees(np.arctan2(np.linalg.norm(np.cross(n, pos)), n @ pos))
        twist_error = abs((angle - truth[key]["phase_deg"] + 180) % 360 - 180)
        print(key, "normal and twist errors in degrees", normal_error, twist_error)
        errors.append((normal_error, twist_error))
    assert len(errors) == 8 and np.max(errors) < 0.0001
    print("Maximum errors", np.max(errors, axis=0))


if __name__ == "__main__":
    check()
