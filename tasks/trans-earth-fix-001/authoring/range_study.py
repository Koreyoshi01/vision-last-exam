"""Author-side EPIC calibration and fixed-specification validation.

Run without arguments to recalculate the statistics from the saved records.
Pass a cache directory to recheck NASA records and extract all radii again.
Only that optional reproduction step needs archival network access.
"""

import argparse
import ast
import io
import json
import math
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from hashlib import sha256
from pathlib import Path
from statistics import median

import cv2
import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
PROTOCOL = HERE / "range_protocol.json"
PLAN = json.loads(PROTOCOL.read_bytes())
API = PLAN["source"]


def fetch(url, path):
    if not path.exists():
        temp = path.with_suffix(path.suffix + ".part")
        subprocess.run(
            [
                "curl",
                "-fsSL",
                "--max-time",
                "45",
                "--retry",
                "3",
                "--connect-timeout",
                "12",
                url,
                "-o",
                str(temp),
            ],
            check=True,
        )
        temp.replace(path)
    return path.read_bytes()


def select(cache, month):
    missed = []
    for day in range(5, 15):
        date = f"{month}-{day:02d}"
        shots = json.loads(
            fetch(f"{API}/api/natural/date/{date}", cache / (date + ".json"))
        )
        if not isinstance(shots, list):
            raise TypeError(f"Unexpected daily listing for {date}")
        if not shots:
            missed.append(date)
            continue
        noon = datetime.fromisoformat(date + " 12:00:00")

        def rank(s, noon=noon):
            return abs(datetime.fromisoformat(s["date"]) - noon), s["image"]

        s = min(shots, key=rank)
        name = s["image"] + ".jpg"
        path = cache / name
        url = f"{API}/archive/natural/{date.replace('-', '/')}/jpg/{name}"
        raw = fetch(url, path)
        with Image.open(io.BytesIO(raw)) as im:
            assert im.size == (1080, 1080), (name, im.size)
            saved = ast.literal_eval(im.info["comment"].decode("ascii"))
            for key in ("centroid_coordinates", "dscovr_j2000_position"):
                assert s[key] == saved[key], (name, key)
        position = [s["dscovr_j2000_position"][d] for d in "xyz"]
        return {
            "date": date,
            "skipped_empty": missed,
            "image": s["image"],
            "utc": s["date"],
            "sha256": sha256(raw).hexdigest(),
            "km_xyz": position,
        }
    return {"month": month, "skipped_empty": missed}


def cohort(cache, part):
    months = [f"{y}-{m:02d}" for y in PLAN[part + "_years"] for m in range(1, 13)]
    with ThreadPoolExecutor(max_workers=4) as pool:
        return list(pool.map(lambda m: select(cache, m), months))


def extract(cache, record):
    # This uses only the radius estimator already frozen in the optical solver.
    # No ephemeris enters the extraction.
    sys.path.insert(0, str(HERE.parent / "solution"))
    from navigate import limb_fit

    sys.path.pop(0)
    path = cache / (record["image"] + ".jpg")
    rgb = cv2.imread(str(path)).astype(np.float32)
    m = rgb.sum(axis=2)
    y, x = np.where(m > 30)
    origin = x.mean(), y.mean()
    init = np.sqrt(len(x) / np.pi)
    _, r = limb_fit(m / 3, origin, init, 60)
    _, haze = limb_fit(m / 3, origin, init, 10)
    record.update(
        radius_px=float(r),
        diagnostic_haze_px=float(haze),
        km=math.hypot(*record["km_xyz"]),
    )


def annotate(rows, K):
    for row in rows:
        row["predicted_km"] = K / row["radius_px"]
        row["relative_error"] = row["predicted_km"] / row["km"] - 1


def budget(rows):
    max_rel = max(abs(r["relative_error"]) for r in rows)
    smallest = min(r["radius_px"] for r in rows)
    reserve = 0.25 / smallest
    ticks = math.ceil((max_rel + reserve) * 2000)
    return {
        "max_rel": max_rel,
        "minimum_radius_px": smallest,
        "reserve": reserve,
        "relative_limit": ticks / 2000,
    }


def training(cache):
    scale = cohort(cache, "scale")
    tol = cohort(cache, "tolerance")
    for row in scale + tol:
        extract(cache, row)
    K = round(median(r["km"] * r["radius_px"] for r in scale))
    annotate(scale + tol, K)
    return dict(
        protocol_sha256=sha256(PROTOCOL.read_bytes()).hexdigest(),
        K_km_px=K,
        **budget(tol),
        scale=scale,
        tolerance=tol,
    )


def validate(cache, fit):
    planned = cohort(cache, "holdout")
    missing = [r for r in planned if "image" not in r]
    heldout = [r for r in planned if "image" in r]
    for row in heldout:
        extract(cache, row)
    annotate(heldout, fit["K_km_px"])
    names = [r["image"] for r in fit["scale"] + fit["tolerance"] + heldout]
    assert len(set(names)) == len(names) == 60 - len(missing)
    assert all(5 <= int(name[14:16]) <= 14 for name in names)
    errors = [abs(r["relative_error"]) for r in heldout]
    return {
        "holdout": heldout,
        "empty_windows": missing,
        "maximum": max(errors),
        "passed": sum(x <= fit["relative_limit"] for x in errors),
    }


def compare(a, b):
    if isinstance(a, float):
        assert math.isclose(a, b, rel_tol=1e-8, abs_tol=1e-8), (a, b)
    elif isinstance(a, list):
        for left, right in zip(a, b, strict=True):
            compare(left, right)
    elif isinstance(a, dict):
        assert a.keys() == b.keys()
        for key, val in a.items():
            compare(val, b[key])
    else:
        assert a == b, (a, b)


def report():
    # Recheck the stored partition, telemetry and uncertainty calculations offline.
    lock = HERE / "range_calibration.json"
    fit = json.loads(lock.read_bytes())
    check = json.loads((HERE / "range_validation.json").read_bytes())
    assert fit["protocol_sha256"] == sha256(PROTOCOL.read_bytes()).hexdigest()
    assert check["lock_sha256"] == sha256(lock.read_bytes()).hexdigest()
    K = fit["K_km_px"]
    images = set()
    for name, rows in (
        ("scale", fit["scale"]),
        ("tolerance", fit["tolerance"]),
        ("holdout", check["holdout"]),
    ):
        months = {
            f"{year}-{m:02d}" for year in PLAN[name + "_years"] for m in range(1, 13)
        }
        if name == "holdout":
            for window in check["empty_windows"]:
                month = window["month"]
                assert window["skipped_empty"] == [
                    f"{month}-{d:02d}" for d in range(5, 15)
                ]
                months.remove(month)
        for r in rows:
            day = int(r["date"][-2:])
            month = r["date"][:7]
            assert 5 <= day <= 14
            assert r["skipped_empty"] == [f"{month}-{d:02d}" for d in range(5, day)]
            months.remove(month)
            assert r["image"] not in images
            images.add(r["image"])
            compare(math.hypot(*r["km_xyz"]), r["km"])
            compare(K / r["radius_px"], r["predicted_km"])
            compare(K / (r["radius_px"] * r["km"]) - 1, r["relative_error"])
        assert not months
        worst = max(abs(r["relative_error"]) for r in rows)
        shifts = [r["diagnostic_haze_px"] - r["radius_px"] for r in rows]
        print(
            name,
            len(rows),
            "max error (%)",
            100 * worst,
            "haze minus arc (px)",
            min(shifts),
            median(shifts),
            max(shifts),
        )
    scale = [r["radius_px"] * r["km"] for r in fit["scale"]]
    assert round(median(scale)) == K
    quantities = budget(fit["tolerance"])
    for k, v in quantities.items():
        compare(v, fit[k])
    limit = quantities["relative_limit"]
    print("K (km px)", K, "tolerance (%)", 100 * limit)
    errs = [abs(r["relative_error"]) for r in check["holdout"]]
    compare(max(errs), check["maximum"])
    assert sum(e <= limit for e in errs) == check["passed"]
    print(
        "Held out",
        check["passed"],
        "of",
        len(errs),
        "empty windows",
        len(check["empty_windows"]),
    )
    # The following sensitivity diagnostic does not set the tolerance.
    u = max(abs(median(scale[:i] + scale[i + 1 :]) / K - 1) for i in range(len(scale)))
    bound = (1 + fit["max_rel"]) * (1 + u) / (1 - fit["reserve"]) - 1
    print(
        "Leave-one-out scale shift (%)", 100 * u, "perturbed envelope (%)", 100 * bound
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path, nargs="?")
    parser.add_argument(
        "--record",
        action="store_true",
        help="Author run only. Create new, never overwrite.",
    )
    parser.add_argument("--fit-only", action="store_true")
    args = parser.parse_args()
    cache = args.cache
    if cache is None:
        report()
        return
    cache.mkdir(parents=True, exist_ok=True)
    fitted = training(cache)
    lock = HERE / "range_calibration.json"

    def verify_or_record(file, obj):
        if args.record and not file.exists():
            with file.open("x") as f:
                json.dump(obj, f, indent=2, allow_nan=False)
                f.write("\n")
        compare(obj, json.loads(file.read_bytes()))

    verify_or_record(lock, fitted)
    print("K (km px)", fitted["K_km_px"])
    print("Calibration maximum error", fitted["max_rel"], "reserve", fitted["reserve"])
    print("Frozen relative tolerance", fitted["relative_limit"])
    if args.fit_only:
        return
    results = validate(cache, fitted)
    results["lock_sha256"] = sha256(lock.read_bytes()).hexdigest()
    verify_or_record(HERE / "range_validation.json", results)
    print("Held out", results["passed"], "of", len(results["holdout"]))
    print("Held-out maximum absolute relative error", results["maximum"])
    report()


if __name__ == "__main__":
    main()
