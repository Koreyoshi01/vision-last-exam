"""No-photo controls, bright-arc sensitivity, coast registration and sign margins."""

import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import cv2
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "solution"), str(ROOT / "tests")]
import earth_decode
import evaluate
import navigate

ASSETS = ROOT / "environment/assets"


def no_photos():
    # Neither this predictor nor the catalogs receive image bytes, sizes,
    # telemetry or visibility subsets. Try matching each view to an eighth
    # of each catalog by list order, a direct test for accidental grouping.
    coast, stars, pilots = [
        np.array(json.loads((ASSETS / (name + ".json")).read_text()))
        for name in ("coast", "sky", "pilot")
    ]
    from survey import catalog

    assert stars.shape == (6, 5000)
    stars = catalog(ASSETS / "sky.json")
    layout = np.array(json.loads((ASSETS / "array.json").read_text()))
    panels = np.array(json.loads((ASSETS / "panel.json").read_text()))
    for maps in panels:
        for pairing in maps:
            assert np.all(pairing != np.arange(240))
            assert np.all(pairing[pairing] == np.arange(240))
    assert layout.shape == (2, 240, 2) and all(
        len(np.unique(x, axis=0)) == 240 for x in layout
    )
    assert (len(coast), len(stars), len(pilots)) == (3997, 5000, 18)
    assert np.max(abs(np.linalg.norm(stars, axis=1) - 1)) < 2e-12
    assert np.linalg.norm(pilots, axis=1).max() < np.tan(np.deg2rad(7))
    pred = {}
    for j, (land, sky, cal) in enumerate(
        zip(*[np.array_split(c, 8) for c in (coast, stars, pilots)])
    ):
        x, y = np.deg2rad(land.T)
        v = np.array([np.cos(y) * np.cos(x), np.cos(y) * np.sin(x), np.sin(y)]).mean(1)
        lon = np.rad2deg(np.arctan2(v[1], v[0]))
        lat = np.clip(np.rad2deg(np.arctan2(v[2], np.hypot(*v[:2]))), -32, 32)
        # A simple order-dependent orientation guess, using both remaining lists.
        az = np.angle(sky[:, 0].mean() + 1j * sky[:, 1].mean(), deg=True)
        roll = np.angle(cal[:, 0].mean() + 1j * cal[:, 1].mean(), deg=True)
        pred[f"view_{j + 1:02d}"] = {
            "lat_deg": float(lat),
            "lon_deg": float(lon),
            "range_km": 1500000.0,
            "phase_deg": float((az - roll - lon) % 360),
        }
    return pred


def check():
    pred = no_photos()
    gt = evaluate.read(ROOT / "tests/gt.json")
    with TemporaryDirectory() as folder:
        path = Path(folder) / "answer.json"
        path.write_text(json.dumps(pred))
        got = evaluate.read(path)
        print(
            "Catalog-order directions within limit",
            sum(evaluate.angle(got[k], gt[k]) <= 0.45 for k in gt),
        )
        assert not evaluate.grade(path, gt)
    # Without image bytes the five shared JSON files and indexed names
    # are unchanged under every permutation of the eight exposure triplets.
    print(
        "Minimum separation between labeled directions",
        min(evaluate.angle(gt[k], gt[t]) for k in gt for t in gt if k != t),
    )
    print(
        "Minimum absolute EPIC latitude",
        min((abs(v["lat_deg"]), k) for k, v in gt.items()),
    )
    for p in [ROOT / "authoring/calibration.jpg"] + [ASSETS / (k + ".jpg") for k in gt]:
        level = earth_decode.image(p).astype(np.float32).mean(axis=2)
        y, x = np.where(level > 10)
        r0 = np.sqrt(len(x) / np.pi)
        radii = [
            navigate.limb_fit(level, (x.mean(), y.mean()), r0, cut)[1]
            for cut in (10, 60)
        ]
        print(
            p.stem,
            "faint, bright, delta px",
            *np.round([*radii, radii[0] - radii[1]], 5),
        )
    earth, shores = navigate.atlas(ASSETS / "coast.json")
    key = "view_04"
    center, radius, shoreline, _ = navigate.evidence(ASSETS / (key + ".jpg"))
    first, _score = navigate.coarse(earth, center, radius, shoreline, diagnostics=True)
    best = navigate.refine(first, shores, center, radius, shoreline)
    # Test nearby basins and local sensitivity to fractional-degree shifts.
    lat, lon = np.deg2rad(shores[:, 1]), np.deg2rad(shores[:, 0])
    heat = shoreline(3)

    def value(p, q):
        a, b = np.deg2rad([p, q])
        f = np.cos(lat) * np.cos(lon - b)
        u = center[0] + (radius - 1) * np.cos(lat) * np.sin(lon - b)
        v = center[1] - (radius - 1) * (np.sin(lat) * np.cos(a) - f * np.sin(a))
        w = np.maximum(0, np.sin(lat) * np.sin(a) + f * np.cos(a) - 0.25)
        z = cv2.remap(
            heat, u.astype(np.float32), v.astype(np.float32), cv2.INTER_LINEAR
        )
        return np.average(z.ravel(), weights=w)

    t = gt[key]

    def distance(p, q):
        a, b = np.deg2rad([p, float(t["lat_deg"])])
        return np.rad2deg(
            np.arccos(
                np.clip(
                    np.sin(a) * np.sin(b)
                    + np.cos(a)
                    * np.cos(b)
                    * np.cos(np.deg2rad(q - float(t["lon_deg"]))),
                    -1,
                    1,
                )
            )
        )

    grid = np.array(
        [
            (value(p, q), distance(p, q))
            for p in first[0] + np.arange(-40, 41) * 0.05
            for q in first[1] + np.arange(-40, 41) * 0.05
        ]
    )
    print("view_04 coarse, refined fix, error", first, best, distance(*best))
    print("view_04 grid peak and error", grid[grid[:, 0].argmax()])
    print("Best outside 0.45 deg in grid", grid[grid[:, 1] > 0.45, 0].max())
    print("Best outside 1 deg in grid", grid[grid[:, 1] > 1, 0].max())
    assert grid[grid[:, 0].argmax(), 1] <= 0.45


if __name__ == "__main__":
    check()
