"""Reconstruct inputs and independent labels from public records. Author side only."""

import ast
import datetime
import hashlib
import io
import json
import math
import random
import subprocess
import sys
from pathlib import Path

import numpy as np
from bench import capture, sky
from PIL import Image

TASK = Path(__file__).resolve().parents[1]
ASSETS = TASK / "environment/assets"
CACHE = Path(sys.argv[1])
CACHE.mkdir(exist_ok=True, parents=True)
EPIC = "https://epic.gsfc.nasa.gov"
LAND = (
    "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/"
    "ca96624a56bd078437bca8184e78163e5039ad19/geojson/ne_50m_land.geojson"
)
SHA = {
    "20230915111526": "e752681b60a9bc065ef3e08908dbda8ae43f41da015a7bee574d02122357b253",
    "20231215145131": "03a7138f4ac2f48ccd76485a857ae5c06fa1e969ac59d916f1465b5fc5ed5c15",
    "20240315092724": "dd51186513095afd2c0365f499d1ab0d929bbbab342847ab556cef4aac1ad3f5",
    "20240615160215": "e919b7557dc4f07bca66c62bb38bf26ca2f9639e4733c8b574bb501beb361bda",
    "20240915190502": "adacb740297be455d9148e7099f2fe54adbe659212bdf73485464c50779b489e",
    "20241215171659": "84d88191d4a22ff192bf240deb7a100575019416aaca4f2899dd9dbe596b0b38",
    "20250315165817": "02b79b6d831146904f29681f76f425db9793b5d52e6e0b2d8f44e5efb7ebfd71",
    "20250615105343": "ccd4ffa8bc1ba5d992b99de67f2f59c15160beedafec6896d91d65be0af7397b",
}


def fetch(url, name, digest=None):
    path = CACHE / name
    if not path.exists():
        subprocess.run(
            ["curl", "-fsSL", "--retry", "3", url, "-o", str(path)], check=True
        )
    raw = path.read_bytes()
    if digest and hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError(f"Unexpected source bytes for {name}")
    return raw


def sample():
    rng = random.Random(754830)
    records = []
    for stamp in sorted(SHA):
        date = datetime.date.fromisoformat(stamp[:8]).isoformat()
        shots = json.loads(fetch(f"{EPIC}/api/natural/date/{date}", date + ".json"))
        candidates = [
            s
            for s in shots
            if any(
                a < s["centroid_coordinates"]["lon"] < b
                for a, b in ((-100, -40), (0, 143))
            )
        ]
        shot = rng.choice(candidates)
        if shot["image"] != "epic_1b_" + stamp:
            raise ValueError(
                "NASA's listing changed. Review the selection before rebuilding."
            )
        records.append((date, shot))
    rng.shuffle(records)
    return records


def clean(raw, shot):
    # EPIC's JPEG COM segment literally contains the spacecraft coordinates.
    image = Image.open(io.BytesIO(raw))
    assert image.size == (1080, 1080) and [k for k, _ in image.applist] == [
        "APP0",
        "COM",
    ]
    comment = image.info["comment"]
    sensor = ast.literal_eval(comment.decode("ascii"))
    for key in ("centroid_coordinates", "dscovr_j2000_position"):
        assert sensor[key] == shot[key]
    segment = bytes.fromhex("fffe") + (len(comment) + 2).to_bytes(2, "big") + comment
    assert raw.count(segment) == 1
    clean_bytes = raw.replace(segment, b"", 1)
    result = Image.open(io.BytesIO(clean_bytes))
    assert [k for k, _ in result.applist] == ["APP0"] and not result.getexif()
    assert result.tobytes() == image.tobytes()
    return clean_bytes


def prepare_anchor():
    name = "epic_1b_20151031003633.jpg"
    raw = fetch(
        f"{EPIC}/archive/natural/2015/10/31/jpg/{name}",
        name,
        "071c122b9194d2465f30932dc34e274bdd4260300d11ef7a281d1c87d90e9fa8",
    )
    record = ast.literal_eval(
        Image.open(io.BytesIO(raw)).info["comment"].decode("ascii")
    )
    assert (
        round(math.sqrt(sum(v * v for v in record["dscovr_j2000_position"].values())))
        == 1453261
    )
    (TASK / "authoring/calibration.jpg").write_bytes(clean(raw, record))


def build():
    prepare_anchor()
    ASSETS.mkdir(parents=True, exist_ok=True)
    (TASK / "tests").mkdir(exist_ok=True)
    land = json.loads(
        fetch(
            LAND,
            "land.geojson",
            "e874b27a51d146452be360cafb3cc50c86001074a67d534113e6534682f9826b",
        )
    )
    polygons = []
    for feature in land["features"]:
        geom = feature["geometry"]
        assert geom["type"] in ("Polygon", "MultiPolygon")
        coords = geom["coordinates"]
        polygons.extend(coords if geom["type"] == "MultiPolygon" else [coords])
    points = np.vstack([polygon[0] for polygon in polygons])
    rng = np.random.default_rng(8843)
    rng.shuffle(points)
    # Spatial thinning limits catalog size. No camera data enter this step.
    idx = np.unique(np.floor(points / 1.5), axis=0, return_index=True)[1]
    rng.shuffle(idx)
    (ASSETS / "coast.json").write_text(
        json.dumps(points[idx].tolist(), separators=(",", ":")) + "\n"
    )
    labels = {}
    vectors = []
    stars = sky(ASSETS)
    camera = np.random.default_rng(5912378)
    for i, (date, shot) in enumerate(sample(), start=1):
        name = f"view_{i:02d}"
        filename = shot["image"] + ".jpg"
        url = f"{EPIC}/archive/natural/{date.replace('-', '/')}/jpg/{filename}"
        raw = fetch(url, filename, SHA[shot["image"][-14:]])
        (ASSETS / f"{name}.jpg").write_bytes(clean(raw, shot))
        coords = shot["centroid_coordinates"]
        vec = [shot["dscovr_j2000_position"][c] for c in "xyz"]
        vectors.append(vec)
        roll = capture(stars, vec, ASSETS / f"sky_{i:02d}.png", camera)
        labels[name] = dict(
            lat_deg=coords["lat"],
            lon_deg=coords["lon"],
            range_km=math.hypot(*vec),
            phase_deg=roll,
        )
    from earth_readout import install

    install(ASSETS)
    (TASK / "authoring/position.json").write_text(json.dumps(vectors, indent=2) + "\n")
    (TASK / "tests/gt.json").write_text(json.dumps(labels, indent=2) + "\n")


if __name__ == "__main__":
    build()
