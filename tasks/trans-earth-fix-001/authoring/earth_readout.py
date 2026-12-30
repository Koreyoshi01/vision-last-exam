"""Simulate an image guide calibrated by interference between five plane waves."""

from pathlib import Path

import cv2
import numpy as np
from PIL import Image

N = 135
M = 42


def huffman(segment):
    """Map JPEG entropy prefixes to DC sizes or AC run/size pairs."""
    j = 17
    codes = {}
    v = 0
    for length, count in enumerate(segment[1:17], 1):
        for _ in range(count):
            codes[f"{v:0{length}b}"] = segment[j]
            j += 1
            v += 1
        v *= 2
    assert j == len(segment)
    # Decode up to eight bits in one lookup.
    short = [None] * 256
    for key, value in codes.items():
        if len(key) <= 8:
            low = int(key, 2) << (8 - len(key))
            for k in range(low, low + (1 << (8 - len(key)))):
                short[k] = (value, len(key))
    return short, codes


def move_tiles(raw, order):
    """Repack the source 4:4:4 JPEG blocks without requantizing their pixels."""
    assert raw[:2] == b"\xff\xd8" and raw[-2:] == b"\xff\xd9"
    pos = 2
    header = raw[:2]
    tables = {}
    while True:
        tag = raw[pos + 1]
        n = int.from_bytes(raw[pos + 2 : pos + 4], "big")
        payload = raw[pos + 4 : pos + 2 + n]
        if tag == 0xC4:
            table = payload[0]
            tables[table] = huffman(payload)
            if table < 16:
                # The new tile order can require DC sizes absent from the
                # source. Use four-bit DC prefixes equal to the symbol.
                payload = bytes([table, 0, 0, 0, 12]) + bytes(12) + bytes(range(12))
        elif tag == 0xC0:
            assert payload == bytes.fromhex(
                "08 0438 0438 03 01 11 00 02 11 01 03 11 01"
            )
        elif tag == 0xDA:
            assert payload == bytes.fromhex("03 01 00 02 11 03 11 00 3f 00")
        else:
            assert tag in (0xE0, 0xDB)
        header += raw[pos : pos + 2] + (len(payload) + 2).to_bytes(2, "big") + payload
        pos += n + 2
        if tag == 0xDA:
            break
    stream = raw[pos:-2].replace(b"\xff\x00", b"\xff")
    bits = f"{int.from_bytes(stream, 'big'):0{8 * len(stream)}b}"
    i = 0

    def read(table):
        nonlocal i
        short, codes = tables[table]
        if len(bits) - i >= 8:
            result = short[int(bits[i : i + 8], 2)]
            if result is not None:
                value, n = result
                i += n
                return value
        for n in range(1, 17):
            key = bits[i : i + n]
            if key in codes:
                i += n
                return codes[key]
        raise ValueError("invalid JPEG entropy code")

    prev = [0, 0, 0]
    blocks = []
    for _ in range(N * N):
        cell = []
        for k, t in enumerate([0, 1, 1]):
            n = read(t)
            if n:
                value = int(bits[i : i + n], 2)
                if value < 1 << (n - 1):
                    value += 1 - (1 << n)
                prev[k] += value
                i += n
            begin = i
            count = 1
            while count < 64:
                v = read(t + 16)
                if not v:
                    break
                count += 1 + v // 16
                i += v % 16
            assert count <= 64
            cell.append((prev[k], bits[begin:i]))
        blocks.append(cell)
    assert 0 <= len(bits) - i < 8
    prev = [0, 0, 0]
    output = []
    for j in order:
        for k, (dc, ac) in enumerate(blocks[j]):
            delta = dc - prev[k]
            n = abs(delta).bit_length()
            assert n <= 11
            output.append(f"{n:04b}")
            if n:
                value = delta if delta > 0 else (1 << n) - 1 + delta
                output.append(f"{value:0{n}b}")
            output.append(ac)
            prev[k] = dc
    data = "".join(output)
    data += "1" * (-len(data) % 8)
    return (
        header
        + int(data, 2).to_bytes(len(data) // 8, "big").replace(b"\xff", b"\xff\x00")
        + b"\xff\xd9"
    )


def permutation(seed=914052):
    rng = np.random.default_rng(seed)
    p = np.arange(N * N)
    mask = np.arange(N * N) > 1
    mask[N] = False
    p[mask] = rng.permutation(p[mask])
    return p


def connections(axis):
    return np.arange(N * N).reshape(N, N).swapaxes(0, axis).reshape(-1, 3)


def guides(root, feed, seed=914052):
    rng = np.random.default_rng([3813, seed])
    # This five-source configuration has well-separated correlation peaks.
    q = np.random.default_rng(1179).integers(-67, 68, (5, 2))
    positions = np.indices((N, N)).reshape(2, -1).T[feed]
    modes = np.exp(2j * np.pi / N * (positions @ q.T))
    w = rng.uniform(0.7, 1.15, (5, M)) * np.exp(2j * np.pi * rng.random((5, M)))
    w[:, 0] = 0
    light = abs(modes @ w) ** 2
    alltruth = []
    for arm in range(2):
        # A 3-port balanced amplifier precedes a persistent, mildly
        # nonlinear readout. The charge has reached a periodic state.
        neighbors = connections(arm)
        a, _, b = np.linalg.svd(rng.normal(size=(len(neighbors), 3, 3)))
        mix = (a * rng.uniform(0.8, 1.1, (len(neighbors), 1, 3))) @ b
        value = np.empty_like(light)
        order = np.r_[0, rng.permutation(np.arange(1, M))]
        amp = rng.uniform(0.7, 1.25, M)
        value[neighbors] = mix @ ((light[:, order] * amp - 5)[neighbors])
        value = value * 650 + rng.uniform(-7000, 7000, (N * N, 1))
        f = rng.choice([0.095, 0.345], (N * N, 1))
        g = rng.choice([0.065, 0.225], (N * N, 1))
        k = rng.choice([-0.35, 0.00, 0.35], (N * N, 1))

        z = value
        for _ in range(55):
            x = value + f * np.roll(z, 1, axis=1) + g * np.roll(z, 4, axis=1)
            z = 2 * x / (1 + f + g + np.sqrt((1 + f + g) ** 2 + 4 * k * x / 65536))
        assert np.min(z) > -32767 and np.max(z) < 32767
        assert (
            abs(
                z
                + f * (z - np.roll(z, 1, axis=1))
                + g * (z - np.roll(z, 4, axis=1))
                + k * z * z / 65536
                - value
            ).max()
            < 1e-7
        )
        cube = np.rint(z + 32768).astype(np.uint16).reshape(N, N, M)
        # Independent sequential addresses of the 15 by 15 readout banks.
        scanner = np.random.default_rng([seed, arm, 1732])
        schedule = scanner.random((9, 9, M)).argsort(axis=2)
        schedule[0, 0] = np.arange(M)
        alltruth.append((order, amp, f, g, k, schedule))
        mapped = schedule.repeat(15, axis=0).repeat(15, axis=1)
        cube = np.take_along_axis(cube, mapped, axis=2)
        frame = (
            cube.transpose(2, 0, 1)
            .reshape(M // 6, 6, N, N)
            .transpose(0, 2, 1, 3)
            .reshape(M // 6 * N, 6 * N)
        )
        Image.fromarray(frame).save(root / f"earth_{arm}.png")

    return alltruth


def install(root, seed=914052):
    root = Path(root)
    order = permutation(seed)
    guides(root, order, seed)
    for p in sorted(root.glob("view_*.jpg")):
        before = cv2.imread(str(p))
        data = move_tiles(p.read_bytes(), order)
        after = cv2.imdecode(np.frombuffer(data, np.uint8), cv2.IMREAD_COLOR)
        ref = before.reshape(N, 8, N, 8, 3).swapaxes(1, 2).reshape(-1, 8, 8, 3)
        got = after.reshape(N, 8, N, 8, 3).swapaxes(1, 2).reshape(-1, 8, 8, 3)
        np.testing.assert_array_equal(got, ref[order])
        p.write_bytes(data)
