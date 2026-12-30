"""Independent checks for the forward record and the local linear shortcut."""

import json
import sys
from pathlib import Path

import cable
import cv2
import generate as maker
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "solution"))
from inspect_plate import _measure
from read import compensators
from tomography import forward, relay_map, signatures


def certify(points):
    """Full column rank on a subset certifies full rank on all allowed pairs."""
    x = (points[:, None] >> np.arange(32, dtype=np.uint32)) & 1
    a, b = np.triu_indices(32, k=1)
    features = np.column_stack(
        (np.ones(len(points), np.uint8), x, x[:, a] * x[:, b])
    ).astype(np.uint8)
    assert features.shape[1] == 529
    basis = {}
    for vector in np.packbits(features, axis=1, bitorder="little"):
        w = int.from_bytes(vector.tobytes(), "little")
        while w:
            i = w.bit_length() - 1
            other = basis.get(i)
            if other is None:
                basis[i] = w
                break
            w ^= other
        if len(basis) == 529:
            return
    raise AssertionError(f"Only {len(basis)} pivots")


def tags(a):
    return a.astype(int) @ (3 ** np.arange(a.shape[-1]))


def relations(a, b, obs, rng):
    # Count compatible states and obtain a reproducible set of legal pairs.
    dest = tags(b)
    order = np.argsort(dest)
    counts = np.bincount(dest, minlength=3 ** b.shape[1])
    offsets = counts.cumsum() - counts
    left = tags((a.astype(int) - obs) % 3)
    mass = counts[left]
    x = rng.integers(0, 65536, 800)
    x = x[mass[x] > 0]
    y = order[offsets[left[x]] + rng.integers(mass[x])]
    assert np.all((a[x].astype(int) - b[y]) % 3 == obs)
    certify((x + 65536 * y).astype(np.uint32))
    return int(mass.sum())


def first_square(code, phase):
    """Count extensions in the old two-row order with the true phase differences."""
    # A B    Known differences on A-B, A-C, A-D, B-D and C-D.
    # C D    B and C are conditionally independent given the A,D pair.
    h, v, d = (code[:, a:b].astype(int) for a, b in ((0, 6), (6, 11), (11, 16)))
    H, V, D = map(tags, (h, v, d))
    ab = tags((h - phase[:6]) % 3)
    ac = tags((v - phase[6:11]) % 3)
    ad = tags((d - phase[11:16]) % 3)
    bd = tags((v + phase[22:27]) % 3)
    cd = tags((h + phase[256:262]) % 3)
    n = np.bincount(V)[ac]
    print(
        "First vertical pair",
        n.sum(),
        "triples before diagonal check",
        n @ np.bincount(H)[ab],
    )
    counts = np.bincount(H * 243 + V, minlength=729 * 243).reshape(729, 243)
    desc = np.argsort(D)
    width = np.bincount(D)
    offsets = width.cumsum() - width
    total = 0
    for i in range(0, len(H), 1024):
        # All possible values for D can be addressed by the diagonal signature.
        group = ad[i : i + 1024]
        size = width[group]
        a = np.repeat(np.arange(i, i + len(group)), size)
        z = desc[
            np.repeat(offsets[group] - (size.cumsum() - size), size)
            + np.arange(size.sum())
        ]
        total += int(counts[ab[a], bd[z]] @ counts[cd[z], ac[a]])
    print("Assignments satisfying all five main edges inside the first square", total)
    assert total > 0


def shortcut(sig, phase):
    rng = np.random.default_rng(631876)
    pairs = []
    code = sig.reshape(65536, 32)
    first_square(code, phase)
    blocks = [slice(0, 6), slice(6, 11), slice(11, 16)]
    for block in blocks:
        vectors = code[:, block]
        n = vectors.shape[1]
        hist = np.bincount(tags(vectors), minlength=3**n)
        assert hist.min() > 0
        print(
            n,
            "digit signatures, min/mean/max counts",
            hist.min(),
            hist.mean(),
            hist.max(),
        )
    for row in phase[:8192].reshape(512, 16):
        for block in blocks:
            pairs.append(relations(code[:, block], code[:, block], row[block], rng))
    print(
        "1536 horizontal, vertical and diagonal joins, min/median/max compatible pairs",
        min(pairs),
        np.median(pairs),
        max(pairs),
        flush=True,
    )
    print(
        "Each join has rank 529 over GF(2) on square-free features of degree at most two."
    )
    for q, offset in enumerate(phase[8316:]):
        assert (37 * q + 4) % 512 != (121 * q + 831) % 512
        relations(
            code[:, [q % 32]],
            code[:, [16 + (13 * q + 2) % 16]],
            np.array([offset]),
            rng,
        )
    print("80 additional single comparisons also have rank 529.")
    for k in range(32):
        assert np.unique(code[:, k]).size == 3
    print(
        "Every attainable neighbor signature has support, all 65536 states survive in each domain."
    )


def check():
    path = ROOT / "environment/assets"
    sample = maker.example()
    assert json.loads((ROOT / "tests/gt.json").read_bytes())[
        "layers"
    ] == maker.layer_rows(sample)
    print("Coated cells", len(sample))
    sites = np.array(
        [
            sum(
                1 << (2 * z + i)
                for z in range(8)
                for i in range(2)
                if (2 * (j % 16) + i, j // 16, z) in sample
            )
            for j in range(512)
        ]
    )
    guide = relay_map(path / "relay.png")
    assert np.array_equal(guide, maker.bundles())
    sig = signatures(guide)
    assert np.unique(sig.reshape(65536, 32), axis=0).shape[0] == 65536
    phase = forward(sig[sites].reshape(512, 32))
    design = np.random.default_rng(np.random.SeedSequence(cable.LOT_SEED).spawn(2)[0])
    _, bus = cable.make_lot(design)
    bus.update(cable.controls()[1], **cable.factory())
    taps, shunt = compensators(bus)
    addresses = np.zeros((172, 32), int)
    for j in range(512):
        for k in range(16):
            for t in range(11):
                r = (j + 13 * t) % 172
                i = bus["ring"][(k + bus["indexing"][r] + 3 * t) % 32] - 1
                addresses[r, i] += 1
    print(
        "Active actuator addresses on primary probes",
        np.count_nonzero(addresses),
        addresses.min(),
        addresses.max(),
    )
    assert addresses.all()
    assert len({(i + 8396 * n) % 41472 for i in range(8396) for n in range(5)}) == 41472
    assert np.array_equal(
        forward(sig[sites].reshape(512, 32) + taps), (maker.probes(sample, bus) + 1) % 3
    )
    active = "".join("".join(grid) for grid in bus["trim"])
    assert np.array_equal(
        shunt,
        [
            sum(active[(i + 8396 * n) % 41472] == "+" for n in range(5))
            for i in range(8396)
        ],
    )
    tags16 = tags(sig.reshape(65536, 32)[:, :16])
    ambiguous = np.flatnonzero(np.bincount(tags16)[tags16[sites]] > 1)
    print("Sites with more than one candidate given 16 modes", ambiguous)
    assert list(ambiguous) == [402]
    alternatives = np.flatnonzero(tags16 == tags16[sites[402]])
    assert len(alternatives) == 2
    q = 43
    assert (121 * q + 831) % 512 == 402
    assert (
        len(np.unique(sig.reshape(65536, 32)[alternatives, 16 + (13 * q + 2) % 16]))
        == 2
    )
    print("The alternate coating is excluded by cross-mode acquisition", 8316 + q)
    print("All 8396 commands agree using scalar and vectorized traversal.")
    counts = [
        2 * (sig[sites ^ (1 << i), :2] != sig[sites, :2]).sum((1, 2)) for i in range(16)
    ]
    print(
        "Changed main measurements from one coating flip, min/median/max",
        np.min(counts),
        np.median(counts),
        np.max(counts),
    )
    plates, gates = maker.hardware()
    seen = [_measure(p) for p in sorted(path.glob("pupil_*.png"))]
    assert {a: b for a, b, c in seen} == dict(
        zip(maker.DIRECTIONS, maker.microscope(plates))
    )
    print(
        "Apertures and socket matches",
        sum(map(len, plates)),
        "worst residual",
        max(c for a, b, c in seen),
    )
    powers = maker.scans(plates, sample, gates, bus)
    ramp = (np.arange(1296) + 0.5) / 1296
    for i, frame in enumerate(powers):
        raw = cv2.imread(str(path / f"scan_{i + 1:02d}.png"), -1)
        measured = raw.reshape(46, 36, 46, 36).transpose(0, 2, 1, 3).reshape(-1, 1296)
        assert np.array_equal(measured, np.floor(6 * frame.reshape(-1, 1) + ramp))
    print("Matching detector subpixels", powers.size * 1296, flush=True)
    shortcut(sig, phase)


if __name__ == "__main__":
    check()
