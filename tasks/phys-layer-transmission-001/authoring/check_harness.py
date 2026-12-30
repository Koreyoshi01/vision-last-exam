"""Independent finite checks on the calibration cycle."""

import sys
from pathlib import Path

import cv2
import numpy as np
from cable import controls, factory
from identifiability import prove

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "solution/bus"))
from trim import Response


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
        for i, j in zip(*np.where(ss < 20**2 * x.size)):
            if i // 4 == j // 4:
                continue
            u = g[i, 80:-80:5, d::4]
            v = g[j, 80:-80:5, : 664 - d : 4]
            err = cv2.absdiff(u, v)[(u > 17) & (v > 17)].mean()
            hits.append((i // 4, j // 4, err))
    edges = {(i, j) for i, j, e in hits if e < 6}
    residuals = sorted(e for _, _, e in hits)
    assert len(edges) == sum(e < 6 for e in residuals)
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
    print("max fine span", np.ptp(readings, axis=0).max() * 0.43)
    assert np.ptp(readings, axis=0).max() * 0.43 < 30
    assert np.allclose(
        (phase - phase[0] + 30) % 60 - 30, 0.43 * (readings - readings[0]), atol=1.0e-10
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


def check_photos():
    import json
    import subprocess
    from tempfile import TemporaryDirectory

    import cable

    with TemporaryDirectory() as folder:
        target = Path(folder) / "settings.json"
        script = ROOT / "solution/bus/read_braid.py"
        subprocess.run(
            [sys.executable, "-B", script, ROOT / "environment/assets", target],
            check=True,
        )
        actual = json.loads(target.read_text())
    design = np.random.default_rng(np.random.SeedSequence(cable.LOT_SEED).spawn(2)[0])
    _, expected = cable.make_lot(design)
    expected.update(controls()[1], **factory(), panel=cable.panel_record())
    for name, value in expected.items():
        if name != "piston_deg":
            assert value == actual[name], name
            print("Matched", name)
    print("All discrete calibration settings agree with production records.")


if __name__ == "__main__":
    verify_field_links(sorted((ROOT / "environment/assets").glob("*.jpg")))
    prove(*controls())
    certify_trim(factory())
    if "--photos" in sys.argv:
        check_photos()
