"""Exact set equality of the discrete emitter records."""

import json
import stat
import sys
from pathlib import Path

LIMIT = 1048576


def reject(_):
    raise ValueError("Not an integer")


def unique(items):
    seen = dict(items)
    if len(seen) != len(items):
        raise ValueError("Repeated key")
    return seen


def read(file):
    info = file.lstat()
    if not stat.S_ISREG(info.st_mode) or info.st_size > LIMIT:
        raise ValueError("Invalid file")
    doc = json.loads(
        file.read_bytes().decode("utf-8"),
        parse_constant=reject,
        parse_float=reject,
        object_pairs_hook=unique,
    )
    if type(doc) is not dict or set(doc) != {"stars"}:
        raise ValueError("Invalid object")
    entries = doc["stars"]
    if type(entries) is not list or len(entries) != 2500:
        raise ValueError("Invalid row count")
    rows = set()
    for r in entries:
        if (
            type(r) is not list
            or len(r) != 8
            or any(type(i) is not int or not 0 <= i <= 66 for i in r)
        ):
            raise ValueError("Invalid row")
        rows.add(tuple(r))
    if len(rows) != 2500:
        raise ValueError("Repeated record")
    return rows


def run():
    truth = read(Path(__file__).with_name("gt.json"))
    try:
        reward = int(read(Path(sys.argv[1])) == truth)
    except (OSError, ValueError, RecursionError, OverflowError):
        reward = 0
    logs = Path(sys.argv[2])
    (logs / "reward.txt").write_text(f"{reward}\n")
    (logs / "report.json").write_text(json.dumps({"reward": reward}) + "\n")


if __name__ == "__main__":
    run()
