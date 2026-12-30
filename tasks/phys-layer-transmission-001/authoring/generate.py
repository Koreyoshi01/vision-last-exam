"""A fixed fabrication record and forward model for the coded-pupil instrument."""

import json
from pathlib import Path
from random import Random

import cv2
import numpy as np

DIRECTIONS = ((0, 0), (-1, 3), (1, 3), (-1, -1), (-3, 0), (3, 0), (-1, -2), (0, 3))
W = H = 32
N = len(DIRECTIONS)
BINS = 46
SIDE = 36
ROOT = Path(__file__).resolve().parents[1]


def example():
    rng = Random(8102395)
    words = [rng.randrange(65536) for _ in range(512)]
    return {
        (2 * (j % 16) + side, j // 16, z)
        for j, w in enumerate(words)
        for z in range(8)
        for side in (0, 1)
        if w >> (2 * z + side) & 1
    }


def bundles():
    rng = Random(85271)
    return [rng.sample(range(32), 32) for _ in range(32)]


def chart(path):
    # A goniometric survey of the fixed inter-stage fiber relays.
    image = np.zeros((1656, 1656, 3), np.uint8)
    image[:] = (28, 17, 11)
    for t, row in enumerate(bundles()):
        for k, w in enumerate(row):
            cx, cy = 53 + 50 * k, 53 + 50 * t
            cv2.circle(image, (cx, cy), 21, (85, 57, 31), 1, cv2.LINE_AA)
            cv2.circle(image, (cx, cy), 2, (185, 116, 42), -1, cv2.LINE_AA)
            a = w * np.pi / 16
            tip = tuple(
                np.rint(
                    256 * np.array([cx + 16 * np.cos(a), cy + 16 * np.sin(a)])
                ).astype(int)
            )
            cv2.line(image, (256 * cx, 256 * cy), tip, (115, 80, 52), 1, cv2.LINE_AA, 8)
            cv2.circle(image, tip, 3 * 256, (242, 252, 246), -1, cv2.LINE_AA, 8)
    assert cv2.imwrite(str(path), image, [cv2.IMWRITE_PNG_COMPRESSION, 9])


def tour(sample, node, beam, guide):
    x, y = 2 * (node % 16), node // 16
    delay = 0
    for t, relay in enumerate(guide):
        if (x + beam // 16, y, t % 8) in sample:
            beam ^= 1
        delay += beam % 3
        beam = relay[beam]
    return delay % 3


def taps(bus, j, k):
    ticks = 0
    for t in range(11):
        r = (j + 13 * t) % 172
        i = bus["ring"][(k + bus["indexing"][r] + 3 * t) % 32] - 1
        if bus["actuators"][r][i] == "+":
            ticks += 1 + (bus["exit"][i] + sum(bus["over"][i])) % 2
    return ticks


def probes(sample, bus):
    guide = bundles()
    out = [
        [tour(sample, j, k, guide) + taps(bus, j, k) for k in range(32)]
        for j in range(512)
    ]
    readings = []
    for j in range(512):
        for k in range(16):
            y, c = divmod(j, 16)
            yp = (y + (k >= 6)) % 32
            if k < 6:
                c += 1
            elif k >= 11:
                c = (c * (3 if y >= 16 else 1) + 1) * (11 if yp >= 16 else 1)
            dest = yp * 16 + c % 16
            readings.append(out[j][k] - out[dest][k])
    for q in range(124):
        readings.append(
            readings[(103 * q + 19) % 8192] + readings[(221 * q + 817) % 8192] + q % 3
        )
    for q in range(80):
        readings.append(
            out[(37 * q + 4) % 512][q % 32]
            - out[(121 * q + 831) % 512][16 + (q * 13 + 2) % 16]
        )
    return np.floor(3 * np.cos(np.pi * (np.array(readings) / 3 + 1 / 12)) ** 2).astype(
        int
    )


def mapping(plates, sample, bus):
    keys = sorted((v, u, d) for d, p in enumerate(plates) for u, v in p)
    assert len(keys) == 8396
    tape = "".join("".join(x) for x in bus["trim"])

    def adjust(i):
        return sum(tape[(i + 8396 * h) % 41472] == "+" for h in range(5))

    return {
        keys[(i * 2821 + 103) % 8396]: (i % 4, m, adjust(i))
        for i, m in enumerate(probes(sample, bus))
    }


def hardware():
    # Generate the physical masks and exposure plan independently of the stack.
    rng = np.random.default_rng(55840)
    plates = []
    for a, b in DIRECTIONS:
        rays = dict.fromkeys(
            (x + a * z, y + b * z) for z in range(N) for y in range(H) for x in range(W)
        )
        port = rng.choice(9, size=len(rays), p=[0.2] + [0.1] * 8)
        plates.append({p: int(t) - 1 for p, t in zip(rays, port) if t})
    gates = rng.binomial(1, 0.39, (8, 64))
    for g in gates.T:
        if g.sum() < 2:
            g[rng.permutation(8)[:3]] = 1
    # The guard stop depends on geometry alone. Do not let a port alias itself.
    kept, lengths = [], []
    for (a, b), plate in zip(DIRECTIONS, plates):
        record, seen = {}, set()
        for (u, v), k in plate.items():
            folded = (u % BINS, v % BINS, k)
            if folded in seen:
                continue
            seen.add(folded)
            lengths.append(
                sum(0 <= u - a * z < W and 0 <= v - b * z < H for z in range(N))
            )
            record[u, v] = k
        kept.append(record)
    lengths = np.array(lengths)
    order = np.random.default_rng(7816).permutation(len(lengths))
    visible = iter((lengths >= 3) | ((lengths == 2) & (order < 0.31 * len(lengths))))
    plates = [{p: k for p, k in row.items() if next(visible)} for row in kept]
    return plates, gates[[0, 1, 2, 3, 5]]


def layer_rows(sample):
    return [
        [
            "".join("1" if (x, y, z) in sample else "0" for x in range(W))
            for y in range(H)
        ]
        for z in range(N)
    ]


def drivers():
    rng = Random(29782)
    return [
        [
            (
                [rng.sample(range(0, 16, 4), 3) for _ in range(4)],
                *(rng.randrange(16) for i in range(3)),
            )
            for _ in range(8)
        ]
        for _ in range(8)
    ]


def fields(plates, sample, harmonic, bus):
    powers = []
    levels = mapping(plates, sample, bus)
    for d, (plate, driver) in enumerate(zip(plates, drivers())):
        active = np.zeros((8, BINS, BINS), np.complex128)
        for (u, v), k in plate.items():
            table, wx, wy, wxy = driver[k]
            bank, m, shunt = levels[v, u, d]
            q = (
                u * u
                + v * v
                + u * v
                + wx * u
                + wy * v
                + wxy * u * v
                + table[bank][m]
                + shunt
            ) * harmonic
            active[k, v % BINS, u % BINS] += np.exp(1j * np.pi / 8 * (q % 16))
        powers.extend(abs(np.fft.fft2(active)) ** 2)
    return np.array(powers)


def detector(path, power):
    # The same optical well is digitized in 1,296 subpixels using a stepped bias.
    signal = power * 6
    assert 0 <= signal.min() and signal.max() <= 65535, signal.max()
    offsets = (np.arange(SIDE * SIDE).reshape(SIDE, SIDE) + 0.5) / SIDE**2
    pixels = np.floor(signal[:, None, :, None] + offsets[None, :, None, :]).astype(
        np.uint16
    )
    im = pixels.reshape(BINS * SIDE, -1)
    assert cv2.imwrite(str(path), im, [cv2.IMWRITE_PNG_COMPRESSION, 9])


def readout():
    rng = Random(245015)
    scans = [
        (j, h, rng.randrange(BINS), rng.randrange(BINS), rng.randint(-5, 5))
        for j in range(5)
        for h in (1, 3)
    ]
    rng.shuffle(scans)
    return scans


def scans(plates, sample, gates, bus):
    images = {
        h: np.einsum("ij,jkl->ikl", gates, fields(plates, sample, h, bus))
        for h in (1, 3)
    }
    y, x = np.indices((BINS, BINS))
    return np.array(
        [
            images[h][j, (y + beta) % BINS, (x + alpha + d * y) % BINS]
            for j, h, alpha, beta, d in readout()
        ]
    )


def microscope(plates):
    rng = Random(51797)
    local = []
    for (a, _), plate in zip(DIRECTIONS, plates):
        A, B, C = list(range(8)), list(range(8)), list(range(8))
        rng.shuffle(B)
        C = rng.sample(C[:6], 6) + rng.sample(C[6:], 2)
        labels = [A, B, C]
        local.append(
            {
                (u, v): labels[(u - min(0, 7 * a)) * 3 // (32 + 7 * abs(a))][k]
                for (u, v), k in plate.items()
            }
        )
    return local


def generate(output, bus=None):
    from cable import acquire
    from pupil import render

    sample = example()
    assets = output / "environment/assets"
    assets.mkdir(exist_ok=True, parents=True)
    (output / "tests").mkdir(exist_ok=True, parents=True)
    (output / "tests/gt.json").write_text(
        json.dumps({"layers": layer_rows(sample)}, indent=2) + "\n", encoding="utf-8"
    )
    if bus is None:
        bus = acquire(assets)
    plates, gates = hardware()
    chart(assets / "relay.png")
    surveyed = microscope(plates)
    for j, idx in enumerate(np.random.default_rng(1874).permutation(N)):
        render(assets / f"pupil_{j + 1}.png", DIRECTIONS[idx], surveyed[idx], 9006 + j)
    for i, frame in enumerate(scans(plates, sample, gates, bus)):
        detector(assets / f"scan_{i + 1:02d}.png", frame)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=ROOT)
    generate(parser.parse_args().out)
