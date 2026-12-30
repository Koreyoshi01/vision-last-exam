"""Check the measurements, ablations, metadata and numerical boundaries."""

import hashlib
import json
import sys
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "solution"), str(ROOT / "tests")]
import evaluate
import navigate
import tracker

anchor = ROOT / "authoring/calibration.jpg"
assert (
    hashlib.sha256(anchor.read_bytes()).hexdigest()
    == "6a6c1a9221400337c5c3d143100279d2b876f77d5b17ae71d5583ae6b22cbb7a"
)
_, area, _, arc = navigate.evidence(anchor)
assert round(area, 1) == round(arc, 1) == 435.0
print("Historical diagnostic radii", area, arc)
ASSETS = ROOT / "environment/assets"
truth = evaluate.read(ROOT / "tests/gt.json")
earth, shores = navigate.atlas(ASSETS / "coast.json")
catalog = tracker.index(ASSETS)
estimates, grid, unfiltered = {}, {}, {}
phase_errors = []
lat, lon = np.deg2rad(np.mgrid[-32:33, 0:-360:-0.5])
print("view    best     far     error(deg)    range(%)")
for key, target in truth.items():
    path = ASSETS / (key + ".jpg")
    img = Image.open(path)
    assert [k for k, _ in img.applist] == ["APP0"] and not img.getexif()
    assert b"centroid_coordinates" not in path.read_bytes()
    data = navigate.evidence(path)
    start, scores = navigate.coarse(earth, *data[:3], diagnostics=True)
    simple = navigate.coarse(earth, *data[:3], high_pass=False)
    a, b = np.deg2rad(start)
    cos_sep = np.sin(a) * np.sin(lat) + np.cos(a) * np.cos(lat) * np.cos(lon - b)
    far = scores[cos_sep < np.cos(np.deg2rad(10))].max()
    distance = 632246036 / data[3]
    p, q = navigate.refine(start, shores, *data[:3])
    grid[key] = dict(
        lat_deg=float(start[0]), lon_deg=float(start[1]), range_km=distance
    )
    unfiltered[key] = dict(
        lat_deg=float(simple[0]), lon_deg=float(simple[1]), range_km=distance
    )
    estimates[key] = dict(
        lat_deg=float(p), lon_deg=float((q + 180) % 360 - 180), range_km=distance
    )
    plate = ASSETS / f"sky_{key[-2:]}.png"
    assert not Image.open(plate).info
    phase = tracker.phase(catalog, plate, p, q, verbose=True)
    phase_errors.append(abs((phase - float(target["phase_deg"]) + 180) % 360 - 180))
    for group in (grid, estimates, unfiltered):
        group[key]["phase_deg"] = phase
    err = evaluate.angle(
        {k: Decimal(str(v)) for k, v in estimates[key].items()}, target
    )
    pct = 100 * abs(distance / float(target["range_km"]) - 1)
    print(f"{key}  {scores.max():.4f}  {far:.4f}  {err:10.4f}  {pct:10.4f}")

assert set(p.name for p in ASSETS.iterdir()) == (
    {k + ".jpg" for k in truth}
    | {f"sky_{k[-2:]}.png" for k in truth}
    | {f"cal_{k[-2:]}.png" for k in truth}
    | {f"probe_{d}_{k:02d}.png" for d in range(2) for k in range(24)}
    | {f"lamp_{d}_{k}.png" for d in range(2) for k in range(8)}
    | {"earth_0.png", "earth_1.png", "sensor.png", "sensor.json"}
    | {"coast.json", "sky.json", "pilot.json", "array.json", "panel.json"}
)
for png in ASSETS.glob("*.png"):
    with Image.open(png) as img:
        assert not img.info and not img.getexif()
print("Max twist error", max(phase_errors))
with TemporaryDirectory() as tmp:
    path = Path(tmp) / "answer.json"

    def score(obj):
        path.write_text(json.dumps(obj))
        return int(evaluate.grade(path, truth))

    prior = {
        k: dict(lat_deg=0, lon_deg=0, range_km=1500000, phase_deg=0) for k in truth
    }
    # A size-only ordering plus the same global atlas for each view.
    names = sorted(truth, key=lambda k: (ASSETS / (k + ".jpg")).stat().st_size)
    by_size = {
        k: dict(lat_deg=0, lon_deg=0, range_km=1560000 - i * 20000, phase_deg=i * 45)
        for i, k in enumerate(names)
    }
    assert score(prior) == score(by_size) == 0
    assert score(estimates) == 1
    antipodal = {
        k: dict(v, phase_deg=(v["phase_deg"] + 180) % 360) for k, v in estimates.items()
    }
    assert score(antipodal) == 0
    print(
        "Prompt / metadata / unfiltered / coarse / full",
        score(prior),
        score(by_size),
        score(unfiltered),
        score(grid),
        score(estimates),
    )

zero = dict(
    lat_deg=Decimal("0"),
    lon_deg=Decimal("180"),
    range_km=Decimal("1000000"),
    phase_deg=Decimal("359.8"),
)
edge = dict(
    lat_deg=Decimal("0.45"),
    lon_deg=Decimal("-180"),
    range_km=Decimal("1002500"),
    phase_deg=Decimal("0.2"),
)
assert evaluate.correct(edge, zero)
assert not evaluate.correct(dict(edge, phase_deg=Decimal("0.200000001")), zero)
assert not evaluate.correct(dict(edge, phase_deg=Decimal("360")), zero)
assert not evaluate.correct(dict(edge, range_km=Decimal("1002500.000001")), zero)
assert not evaluate.correct(dict(edge, lat_deg=Decimal("0.45000001")), zero)
assert not evaluate.correct(dict(edge, lat_deg=True), zero)
assert not evaluate.correct(dict(edge, lon_deg=Decimal("181")), zero)
print("Boundary tests passed")
