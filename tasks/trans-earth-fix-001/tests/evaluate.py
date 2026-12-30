"""Grade a complete set of fixes. The evaluator does not access the network."""
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import stat
import sys

LIMIT = 65536


def unique(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Duplicate key")
    return result


def reject(_):
    raise ValueError("Invalid number")


def read(path):
    info = path.lstat()
    if not stat.S_ISREG(info.st_mode) or info.st_size > LIMIT:
        raise ValueError("Invalid file")
    return json.loads(path.read_text(encoding="utf-8"), parse_int=Decimal, parse_float=Decimal,
                      parse_constant=reject, object_pairs_hook=unique)


def angle(a, b):
    # The haversine remains accurate for small separations and at the date line.
    p, q = map(math.radians, (a["lat_deg"], b["lat_deg"]))
    d = math.radians(float(a["lon_deg"] - b["lon_deg"]))
    h = math.sin((p-q)/2)**2 + math.cos(p)*math.cos(q)*math.sin(d/2)**2
    return math.degrees(2*math.asin(math.sqrt(min(1.0, h))))


def correct(got, expected):
    if type(got) is not dict or got.keys() != expected.keys():
        return False
    if not all(type(v) is Decimal and v.is_finite() for v in got.values()):
        return False
    if not (-90 <= got["lat_deg"] <= 90 and -180 <= got["lon_deg"] <= 180
            and got["range_km"] > 0):
        return False
    distance = expected["range_km"]
    if abs(got["range_km"] - distance) > Decimal("0.0025") * distance:
        return False
    if not 0 <= got["phase_deg"] < 360:
        return False
    delta = abs(got["phase_deg"] - expected["phase_deg"])
    if min(delta, 360 - delta) > Decimal("0.40"):
        return False
    # Allow only floating-point evaluation noise at the trigonometric boundary.
    return angle(got, expected) <= 0.45 + 1e-12


def grade(path, reference):
    got = read(path)
    with localcontext() as context:
        context.prec = LIMIT + 64
        return (type(got) is dict and got.keys() == reference.keys()
                and all(correct(got[k], reference[k]) for k in reference))


if __name__ == "__main__":
    gt = read(Path(__file__).with_name("gt.json"))
    try:
        reward = int(grade(Path(sys.argv[1]), gt))
    except (ValueError, OSError, RecursionError, ArithmeticError):
        reward = 0
    logs = Path(sys.argv[2])
    (logs / "report.json").write_text(json.dumps({"reward": reward}) + "\n")
    (logs / "reward.txt").write_text(f"{reward}\n")
