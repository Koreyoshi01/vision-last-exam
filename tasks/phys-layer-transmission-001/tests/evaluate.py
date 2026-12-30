"""Offline exact-match verifier for the ordered stack of eight masks."""

import json
import re
import stat
import sys
from pathlib import Path

MAX_BYTES = 65_536
ROW = re.compile(r"[01]{32}")


def unique(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("Duplicate key")
    return obj


def reject_number(value):
    raise ValueError("Unexpected numeric value")


def read(path):
    info = path.lstat()
    if not stat.S_ISREG(info.st_mode) or info.st_size > MAX_BYTES:
        raise ValueError("Invalid file")
    with path.open("rb") as stream:
        raw = stream.read(MAX_BYTES + 1)
    if len(raw) > MAX_BYTES:
        raise ValueError("Oversized file")
    obj = json.loads(
        raw.decode("utf-8"),
        object_pairs_hook=unique,
        parse_constant=reject_number,
        parse_float=reject_number,
        parse_int=reject_number,
    )
    if type(obj) is not dict or set(obj) != {"layers"}:
        raise ValueError("Invalid keys")
    layers = obj["layers"]
    if type(layers) is not list or len(layers) != 8:
        raise ValueError("Expected eight layers")
    for layer in layers:
        if type(layer) is not list or len(layer) != 32:
            raise ValueError("Expected 32 rows per layer")
        if any(type(row) is not str or not ROW.fullmatch(row) for row in layer):
            raise ValueError("Expected 32 binary digits per row")
    return layers


if __name__ == "__main__":
    gt, pred, reward_path, report_path = map(Path, sys.argv[1:])
    target = read(gt)
    try:
        layers = read(pred)
    except (ValueError, OSError, RecursionError, OverflowError):
        report = {"valid_format": False, "reward": 0}
    else:
        report = {"valid_format": True, "reward": int(layers == target)}
    report["task"] = "vle/phys-layer-transmission-001"
    report["passed"] = bool(report["reward"])
    report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    reward_path.write_text(str(report["reward"]) + "\n", encoding="ascii")
    print(json.dumps(report))
