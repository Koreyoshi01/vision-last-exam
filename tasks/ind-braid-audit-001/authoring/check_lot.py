"""Reconcile observed events with independent commands and probe shortcuts."""

import json
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import cv2
import numpy as np
from PIL import Image

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "solution"))
from generate import (
    LOT_SEED,
    ROOT,
    controls,
    factory,
    machine_settings,
    make_lot,
    panel_record,
    relay_record,
)
from identifiability import prove
from trim import Response


def score(obj):
    with TemporaryDirectory() as folder:
        if obj is not None:
            (Path(folder) / "answer.json").write_text(json.dumps(obj))
        env = dict(
            os.environ,
            VLE_WORKSPACE_DIR=folder,
            VLE_LOG_DIR=folder,
            VLE_PYTHON=sys.executable,
        )
        subprocess.run(["bash", str(ROOT / "tests" / "test.sh")], check=True, env=env)
        return int((Path(folder) / "reward.txt").read_text())


def verify_field_links(photos):
    # Independent check of every ordered, axis-aligned placement supported by
    # the mechanical stage, including all four rotations of each photograph.
    g = np.array(
        [
            np.rot90(im, k)
            for p in photos
            for im in [cv2.imread(str(p))[:, :, 2]]
            for k in range(4)
        ]
    )
    y, x = np.mgrid[140:520:23, 490:650:13].reshape(2, -1)
    a = g[:, y, x].astype(np.float32)
    am = (a > 17).astype(np.float32)
    a *= am
    hits = []
    for d in range(400, 473):
        b = g[:, y, x - d].astype(np.float32)
        bm = (b > 17).astype(np.float32)
        b *= bm
        ss = (a * a) @ bm.T + am @ (b * b).T - 2 * (a @ b.T)
        for i, j in zip(*np.where(ss < 15**2 * x.size)):
            if i // 4 == j // 4:
                continue
            u = g[i, 80:-80:5, d::4]
            v = g[j, 80:-80:5, : 664 - d : 4]
            err = cv2.absdiff(u, v)[(u > 17) & (v > 17)].mean()
            hits.append((i // 4, j // 4, err))
    edges = {(i, j) for i, j, e in hits if e < 3.5}
    residuals = sorted(e for _, _, e in hits)
    assert len(edges) == sum(e < 3.5 for e in residuals)
    assert edges == {(j, i) for i, j in edges}
    left = set(range(162))
    while left:
        group = {min(left)}
        for _ in range(6):
            group |= {j for i, j in edges if i in group}
        assert len(group) == 6
        left -= group
    print(
        "directed field links",
        len(edges),
        "gap",
        list(map(float, residuals[len(edges) - 1 : len(edges) + 1])),
    )


def certify_trim(d):
    # Independent, unrolled integer impulse responses.
    x = np.array(
        [
            [[1 if c == "+" else -1 for c in line] for line in grid]
            for grid in d["trim"]
        ],
        dtype=np.int64,
    )
    offsets = [
        (t, y + a, w + b)
        for t, y, w in ((0, 0, 0), (1, 0, 0), (2, 0, 0), (3, 5, 7))
        for a, b in (
            [(0, 0)] * 2 + [(p, q) for p in range(-1, 2) for q in range(-1, 2)]
        )
    ]
    K = np.zeros_like(x)
    for idx in offsets:
        K[idx] += 1
    out = sum(np.roll(x, idx, axis=(0, 1, 2)) for idx in offsets)
    shift = np.array(d["origins"])
    op = Response(K, shift)
    readings = op.shift(out, -1)
    sweep = d["sweep"]
    rows = np.argsort(d["row_bus"])
    cols = np.argsort(d["col_bus"])
    phase = np.array(d["piston_deg"])[sweep][:, rows][:, :, cols]
    # Differences are unambiguous despite coarse settings or half-turns.
    print("max fine span", np.ptp(readings, axis=0).max() * 0.52)
    assert np.ptp(readings, axis=0).max() * 0.52 < 30
    assert np.allclose(
        (phase - phase[0] + 30) % 60 - 30, 0.52 * (readings - readings[0]), atol=1.0e-10
    )
    centered = readings - readings.mean(0)
    # Verify each qualification condition over every competitor.
    for axis in (1, 2):
        v = np.moveaxis(centered, axis, 0).reshape(x.shape[axis], -1)
        v = v / np.linalg.norm(v, axis=1, keepdims=True)
        score = v @ v.T
        i = np.eye(len(v), dtype=bool)
        adjacent = np.roll(i, 1, 0) | np.roll(i, -1, 0)
        lo = score[adjacent].min()
        hi = score[~(i | adjacent)].max()
        print("spatial axis", axis, "minimum true similarity", lo, "largest false", hi)
        assert lo > hi
    aligned = op.shift(centered, 1)
    z = np.fft.fft2(aligned / np.linalg.norm(aligned, axis=(1, 2), keepdims=True))
    sims = np.fft.ifft2(z[:, None] * z[None].conj()).real
    k = np.arange(27)
    near = np.roll(k, -1)
    lo = sims[k, near, 0, 0].min()
    sims[k, near, 0, 0] = sims[near, k, 0, 0] = -np.inf
    sims[k, k] = -np.inf
    print(
        "temporal minimum true",
        lo,
        "largest false over distinct writes and translations",
        sims.max(),
    )
    assert lo > sims.max()

    # Find a separating normal for the box vertex x after projecting out
    # physical mirror baselines. The final check uses only integer sums.
    w = np.zeros_like(x, dtype=float)
    for step in range(80):
        signed = x * op.transpose(w)
        if signed.min() > 0.02:
            break
        clipped = x * np.maximum(1 - signed, 0)
        w += op.center(
            np.fft.ifftn(np.fft.fftn(clipped) * op.K / (abs(op.K) ** 2 + 4)).real
        )
    u = np.rint(100000 * op.shift(w, -1)).astype(np.int64)
    u = 27 * u - u.sum(axis=0)
    assert abs(u).max() < 10**10 and not np.any(u.sum(axis=0))
    v = np.stack([np.roll(a, s, axis=(0, 1)) for a, s in zip(u, shift, strict=True)])
    signed = x * sum(
        np.roll(v, tuple(-i for i in delta), axis=(0, 1, 2)) for delta in offsets
    )
    print(
        "integer separating margin",
        signed.min(),
        "nonpositive terms",
        np.sum(signed <= 0),
    )
    assert signed.min() > 0
    assert np.sum(out * v) == np.sum(signed)
    print("unique fine command signs", signed.size)


def probes(record):
    from copy import deepcopy

    assert score(None) == 0
    assert score(record) == 1
    for key in (
        "row_bus",
        "col_bus",
        "sweep",
        "origins",
        "trim",
        "panel",
        "relay",
        "actuators",
        "primary",
        "indexing",
        "ring",
        "exit",
        "over",
    ):
        a = deepcopy(record)
        x = a[key]
        if key in ("trim", "panel"):
            z = x[1][1]
            value = (
                ("+" if z[1] == "-" else "-")
                if key == "trim"
                else str((int(z[1]) + 1) % 6)
            )
            x[1][1] = z[:1] + value + z[2:]
        elif key == "relay":
            x[1][6][6] ^= 1
        elif key in ("actuators", "primary"):
            x[0] = ("+" if x[0][0] == "-" else "-") + x[0][1:]
        elif key == "origins":
            x[2][0] = (x[2][0] + 1) % 48
        elif key == "over":
            x[0][1] += 1
        elif key == "indexing":
            x[1] = (x[1] + 1) % 32
        else:
            x[2], x[3] = x[3], x[2]
        assert score(a) == 0, key
        x.pop()
        assert score(a) == 0, key
    for key, limit, rms in (("peak_deg", 0.045, 0.017), ("runout_deg", 2, 0.75)):
        for n, bound in ((1, limit), (32, rms)):
            for h, expected in [(0.0, 1), (0.00001, 0)]:
                p = np.array(record[key])
                p[:n] += bound + h
                if key == "runout_deg":
                    p %= 360
                assert score(dict(record, **{key: p.tolist()})) == expected
    for n, delta, expected in [
        (1, 180, 0),
        (1536, 180, 1),
        (1, 0.40, 1),
        (1, 0.40001, 0),
        (1536, 0.11, 1),
        (1536, 0.11001, 0),
        (41472, 0.095, 1),
        (41472, 0.09501, 0),
    ]:
        p = np.array(record["piston_deg"])
        p.ravel()[:n] += delta
        assert score(dict(record, piston_deg=(p % 360).tolist())) == expected
    for level in range(6):
        bad = deepcopy(record)
        row = bad["relay"][level][7]
        row[4], row[5] = row[5], row[4]
        assert score(bad) == 0
        row[5] = row[4]
        assert score(bad) == 0
    zero = {
        "ring": list(range(1, 33)),
        "indexing": [0] * 172,
        "actuators": ["+" * 32] * 172,
        "primary": ["+" * 32] * 172,
        "exit": list(range(1, 33)),
        "over": [[0] * 32] * 32,
        "peak_deg": [0] * 32,
        "runout_deg": [0] * 32,
        "piston_deg": np.zeros((27, 48, 32)).tolist(),
        "sweep": list(range(27)),
        "row_bus": list(range(48)),
        "col_bus": list(range(32)),
        "origins": [[0, 0]] * 27,
        "trim": [["+" * 32] * 48] * 27,
        "relay": [
            (8 * np.arange(h * w)).reshape(h, w).tolist()
            for h, w in ((46, 64), (45, 63)) * 3
        ],
        "panel": [["0" * 64] * 46] * 27,
    }
    assert score(zero) == 0
    print("57 verifier probes passed, including all-clear metadata-only guess")


def main():
    photos = [
        ROOT / "environment" / "assets" / f"scan_{k:02d}.jpg" for k in range(1, 163)
    ]
    root = photos[0].parent
    names = (
        ["relay.png"]
        + [f"scan_{k:02d}.png" for k in range(1, 11)]
        + [f"pupil_{k}.png" for k in range(1, 9)]
    )
    assert set(photos) | {root / n for n in names} == set(root.iterdir())
    assert sum(p.stat().st_size for p in root.iterdir()) <= 30 * 2**20
    for n in names:
        with Image.open(root / n) as image:
            assert image.size == (1656, 1656) and not image.info
            assert image.mode == ("I;16" if n.startswith("scan") else "P")
            image.verify()
    for path in photos:
        with Image.open(path) as image:
            assert image.size == (664, 664) and not image.getexif()
            assert all(
                seg == "APP0" and data.startswith(b"JFIF")
                for seg, data in image.applist
            )
    verify_field_links(photos)
    _, d = make_lot(np.random.default_rng(np.random.SeedSequence(LOT_SEED).spawn(1)[0]))
    drive, schedule = controls()
    d.update(
        machine_settings()[-1],
        **schedule,
        **factory(),
        panel=panel_record(),
        relay=relay_record(),
    )
    from reader import generate as optical

    optical.record(d)
    assert d == json.loads((ROOT / "tests" / "gt.json").read_text())
    print(
        "independent settings and record agree, total directed pair contacts",
        np.sum(d["over"]),
    )
    prove(drive, schedule)
    certify_trim(d)
    probes(d)


if __name__ == "__main__":
    main()
