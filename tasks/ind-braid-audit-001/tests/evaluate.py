"""Strict offline grading of the braid inspection ledger."""

import json
import math
import stat
import sys
from pathlib import Path


def reject(value):
    raise ValueError("Invalid number")


def unique(items):
    obj = dict(items)
    if len(items) != len(obj):
        raise ValueError("Repeated key")
    return obj


def read(path):
    info = path.lstat()
    if not stat.S_ISREG(info.st_mode) or info.st_size > 2 * 1024 * 1024:
        raise ValueError("Invalid file")
    obj = json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=reject,
        object_pairs_hook=unique,
    )
    if type(obj) is not dict or set(obj) != {
        "indexing",
        "ring",
        "actuators",
        "primary",
        "exit",
        "over",
        "peak_deg",
        "runout_deg",
        "piston_deg",
        "sweep",
        "row_bus",
        "col_bus",
        "origins",
        "trim",
        "panel",
        "relay",
    }:
        raise ValueError("Invalid keys")
    for key, n in (("sweep", 27), ("row_bus", 48), ("col_bus", 32)):
        a = obj[key]
        if (
            type(a) is not list
            or len(a) != n
            or any(type(v) is not int for v in a)
            or a[:2] != [0, 1]
            or sorted(a) != list(range(n))
        ):
            raise ValueError("Invalid permutation")
    q = obj["origins"]
    if (
        type(q) is not list
        or len(q) != 27
        or q[0] != [0, 0]
        or any(
            type(p) is not list
            or len(p) != 2
            or any(type(v) is not int for v in p)
            or not (0 <= p[0] < 48 and 0 <= p[1] < 32)
            for p in q
        )
    ):
        raise ValueError("Invalid origins")
    for key, n, m, allowed in (("trim", 48, 32, "+-"), ("panel", 46, 64, "012345")):
        a = obj[key]
        if type(a) is not list or len(a) != 27:
            raise ValueError("Invalid grid count")
        for grid in a:
            if (
                type(grid) is not list
                or len(grid) != n
                or any(
                    type(line) is not str or len(line) != m or set(line) - set(allowed)
                    for line in grid
                )
            ):
                raise ValueError("Invalid grid")
    relays = obj["relay"]
    if type(relays) is not list or len(relays) != 6:
        raise ValueError("Invalid relay count")
    for array, (h, w) in zip(relays, ((46, 64), (45, 63)) * 3, strict=True):
        if type(array) is not list or len(array) != h:
            raise ValueError("Invalid array")
        seen = set()
        for i, row in enumerate(array):
            if type(row) is not list or len(row) != w:
                raise ValueError("Invalid row")
            for j, c in enumerate(row):
                if type(c) is not int or not 0 <= c < 8 * h * w or c // 8 in seen:
                    raise ValueError("Invalid tile code")
                if (i < 5 or i >= h - 3 or j < 3 or j >= w - 3) and c != 8 * (
                    i * w + j
                ):
                    raise ValueError("Invalid border")
                seen.add(c // 8)
    offsets = obj["indexing"]
    if (
        type(offsets) is not list
        or len(offsets) != 172
        or offsets[0] != 0
        or any(type(v) is not int or not 0 <= v < 32 for v in offsets)
    ):
        raise ValueError("Invalid distributor settings")
    order = obj["ring"]
    if (
        type(order) is not list
        or len(order) != 32
        or any(type(x) is not int for x in order)
        or order[0] != 1
        or sorted(order) != list(range(1, 33))
    ):
        raise ValueError("Invalid ring")
    for field in ("actuators", "primary"):
        schedule = obj[field]
        if (
            type(schedule) is not list
            or len(schedule) != 172
            or any(
                type(row) is not str or len(row) != 32 or set(row) - set("+-")
                for row in schedule
            )
        ):
            raise ValueError("Invalid actuator commands")
    exit_slots, over = obj["exit"], obj["over"]
    if (
        type(exit_slots) is not list
        or len(exit_slots) != 32
        or any(type(x) is not int for x in exit_slots)
        or set(exit_slots) != set(range(1, 33))
    ):
        raise ValueError("Invalid permutation")
    if type(over) is not list or len(over) != 32:
        raise ValueError("Invalid matrix")
    for i, row in enumerate(over):
        if (
            type(row) is not list
            or len(row) != 32
            or row[i] != 0
            or any(type(x) is not int or x < 0 for x in row)
        ):
            raise ValueError("Invalid matrix row")
    for key in ("peak_deg", "runout_deg"):
        values = obj[key]
        if (
            type(values) is not list
            or len(values) != 32
            or any(type(x) not in (float, int) or not math.isfinite(x) for x in values)
        ):
            raise ValueError("Invalid measurements")
    if any(not 0 <= x < 360 for x in obj["runout_deg"]):
        raise ValueError("Invalid phase")
    arrays = obj["piston_deg"]
    if type(arrays) is not list or len(arrays) != 27:
        raise ValueError("Invalid section count")
    for grid in arrays:
        if type(grid) is not list or len(grid) != 48:
            raise ValueError("Invalid mirror grid")
        for row in grid:
            if (
                type(row) is not list
                or len(row) != 32
                or any(type(x) not in (int, float) or not 0 <= x < 360 for x in row)
            ):
                raise ValueError("Invalid mirror row")
    return obj


def acceptable(submitted, target):
    if any(
        submitted[k] != target[k]
        for k in (
            "exit",
            "over",
            "ring",
            "indexing",
            "actuators",
            "primary",
            "sweep",
            "row_bus",
            "col_bus",
            "origins",
            "trim",
            "panel",
            "relay",
        )
    ):
        return False
    for key, limit, rms in (("peak_deg", 0.045, 0.017), ("runout_deg", 2.0, 0.75)):
        errors = [abs(x - y) for x, y in zip(submitted[key], target[key], strict=True)]
        if key == "runout_deg":
            errors = [min(e, 360 - e) for e in errors]
        if max(errors) > limit + 1e-12:
            return False
        if math.fsum(e * e for e in errors) > 32 * rms * rms + 1e-12:
            return False
    total = 0.0
    for grid, reference in zip(
        submitted["piston_deg"], target["piston_deg"], strict=True
    ):
        errors = [
            abs((x - y + 180) % 360 - 180)
            for row, ref in zip(grid, reference, strict=True)
            for x, y in zip(row, ref, strict=True)
        ]
        # A common sign flip of the complex transfer replaces each error
        # by 180-e. Compare sums of squares to select the better branch.
        if math.fsum(errors) > 90 * len(errors):
            errors = [180 - e for e in errors]
        ss = math.fsum(e * e for e in errors)
        if max(errors) > 0.40 + 1e-12 or ss > 0.11**2 * len(errors) + 1e-9:
            return False
        total += ss
    return total <= 0.095**2 * 27 * 48 * 32 + 1e-8


if __name__ == "__main__":
    gt, pred, reward_path, report_path = map(Path, sys.argv[1:])
    target = read(gt)
    try:
        submitted = read(pred)
    except (ValueError, OSError, RecursionError, OverflowError):
        report = {"valid_format": False, "reward": 0}
    else:
        report = {"valid_format": True, "reward": int(acceptable(submitted, target))}
    report["task"] = "vle/ind-braid-audit-001"
    report["passed"] = bool(report["reward"])
    report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    reward_path.write_text(str(report["reward"]) + "\n", encoding="ascii")
    print(json.dumps(report))
