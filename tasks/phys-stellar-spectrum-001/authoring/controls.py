"""Metadata, symmetry, collision and verifier controls on this instance."""

import json
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import project
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
FILES = ROOT / "environment/assets"
TRUTH = json.loads((ROOT / "tests/gt.json").read_text())
ROWS = TRUTH["stars"]


def check(folder, name, obj, expected=0):
    path = folder / "answer.json"
    if path.exists() or path.is_symlink():
        path.unlink()
    if isinstance(obj, Path):
        path.symlink_to(obj)
    elif obj is not None:
        path.write_bytes(obj if isinstance(obj, bytes) else json.dumps(obj).encode())
    env = dict(
        os.environ,
        VLE_PYTHON=sys.executable,
        VLE_WORKSPACE_DIR=str(folder),
        VLE_LOG_DIR=str(folder),
    )
    subprocess.run(
        ["bash", ROOT / "tests/test.sh"], check=True, env=env, capture_output=True
    )
    reward = int((folder / "reward.txt").read_text())
    assert reward == expected and json.loads((folder / "report.json").read_text()) == {
        "reward": expected
    }
    print(name, reward)


def prior(offset):
    # Any 1250 pairs of distinct trajectories and their negatives sum to zero.
    out = []
    for i in range(1250):
        r = [1, i % 67, i // 67, offset % 67, (offset // 67) % 67, 0, 0, 0]
        out.extend([r, [(-x) % 67 for x in r]])
    return {"stars": out}


def audit():
    metadata = 0
    total = 0
    for p in sorted(FILES.iterdir()):
        raw = p.read_bytes()
        assert raw[:8] == b"\x89PNG\r\n\x1a\n"
        h = 8
        while h < len(raw):
            size = int.from_bytes(raw[h : h + 4], "big")
            assert raw[h + 4 : h + 8] in {b"IHDR", b"IDAT", b"IEND"}
            h += size + 12
        assert h == len(raw)
        with Image.open(p) as im:
            assert not im.info and im.mode.startswith("I;16")
            metadata += im.width * im.height + len(raw)
        total += len(raw)
    assert 0 < total < 30 * 1024 * 1024
    print("PNG files and total bytes", len(list(FILES.iterdir())), total)
    with TemporaryDirectory() as d:
        w = Path(d)
        check(w, "prompt prior", prior(0))
        check(w, "file sizes and dimensions", prior(1 + metadata % 4488))
        check(w, "empty workspace", None)
        check(w, "exact", TRUTH, 1)
        check(w, "reversed", {"stars": ROWS[::-1]}, 1)
        r = ROWS[0].copy()
        r[6] = (r[6] + 1) % 67
        check(w, "single changed bin", {"stars": [r] + ROWS[1:]})
        for label, obj in [
            ("boolean", True),
            ("decimal", float(ROWS[0][0])),
            ("numeric string", str(ROWS[0][0])),
            ("negative", -1),
            ("overflow", 67),
        ]:
            check(w, label, {"stars": [[obj] + ROWS[0][1:]] + ROWS[1:]})
        check(w, "extra field", {**TRUTH, "star": []})
        check(w, "trailing whitespace in key", {"stars ": ROWS})
        check(w, "duplicate row", {"stars": ROWS[:-1] + [ROWS[0]]})
        check(w, "missing row", {"stars": ROWS[:-1]})
        check(w, "extra row", {"stars": ROWS + [ROWS[0]]})
        raw = json.dumps(TRUTH).encode()
        check(w, "repeated key", b'{"stars":null,' + raw[1:])
        check(w, "size limit", raw.ljust(1048576), 1)
        check(w, "over limit", raw.ljust(1048577))
        check(w, "invalid utf-8", b"\xff")
        check(w, "symlink", ROOT / "tests/gt.json")

    # A change in spectral drift can leave the entire t=0 field unchanged.
    alt = np.array(ROWS)
    alt[:2, 7] = (alt[:2, 7] + [1, -1]) % 67
    assert (alt.sum(0) % 67 == 0).all() and len(np.unique(alt, axis=0)) == 2500

    image = project.project(np.asarray(ROWS))
    changed = np.any(image != project.project(alt), axis=(1, 2))
    assert changed.sum() == 30
    print("Changed images", changed.sum())
    print("Detections sharing a bin", image[image > 1].sum(), "of", 35 * 2500)


if __name__ == "__main__":
    audit()
