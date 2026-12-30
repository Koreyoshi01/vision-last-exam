"""Decode public microscope photographs and paired diffraction exposures."""

import json
import sys
from pathlib import Path

import cv2
import numpy as np
from labels import VIEWS
from pairing import N
from panels import calibrate
from screen import screen
from tomography import relay_map, tomography


def read_detector(path):
    raw = cv2.imread(str(path), cv2.IMREAD_UNCHANGED)
    assert raw.shape == (1656, 1656) and raw.dtype == np.uint16
    blocks = raw.reshape(N, 36, N, 36)
    flat = blocks.transpose(0, 2, 1, 3).reshape(N, N, -1)
    assert np.all(flat[:, :, 1:] >= flat[:, :, :-1])
    assert np.ptp(flat, axis=2).max() <= 1
    return blocks.mean(axis=(1, 3)) / 6


def compensators(record):
    active = np.array([list(row) for row in record["actuators"]]) == "+"
    ring = np.array(record["ring"]) - 1
    q = np.array(record["indexing"])
    weight = 1 + (np.array(record["exit"]) + np.sum(record["over"], axis=1)) % 2
    j, k = np.indices((512, 32))
    taps = np.zeros_like(j)
    for n in range(11):
        r = (j + 13 * n) % 172
        tow = ring[(k + 3 * n + q[r]) % 32]
        taps += weight[tow] * active[r, tow]
    trim = (
        np.array([list(row) for grid in record["trim"] for row in grid]).ravel() == "+"
    )
    shunt = np.resize(trim, (5, 8396)).sum(axis=0)
    return taps, shunt


def ports(views, shunt):
    keys = sorted(
        (v, u, VIEWS.index(direction)) for direction, slots in views for u, v in slots
    )
    extra = {keys[(2821 * i + 103) % 8396]: int(value) for i, value in enumerate(shunt)}
    result = []
    for (a, b), slots in sorted(views):
        channels = [[] for _ in range(8)]
        for (u, v), k in slots.items():
            ray = VIEWS.index((a, b))
            q = u * u + u * v + v * v + extra[v, u, ray]
            channels[k].append((u, v, q, ray))
        result.extend(channels)
    return result


def response(channel, relative, h):
    field = np.zeros((N, N), complex)
    for (u, v, q, _), delta in zip(channel, relative):
        shift = q + delta
        field[v % N, u % N] += np.exp((h * shift % 16) * (1j * np.pi / 8))
    return np.abs(np.fft.fft2(field)) ** 2


def solve(views, frames, guide, bus):
    taps, shunt = compensators(bus)
    connected, poses, gates, hist = calibrate(views, frames)

    channels = ports(connected, shunt)
    orders = screen(channels, gates, hist)
    state = tomography(channels, orders, guide, taps)
    row, col = np.indices((N, N))
    predicted = {}
    for h in (1, 3):
        power = np.stack([response(c, d, h) for c, d in zip(channels, orders)])
        predicted[h] = np.einsum("ij,jkl->ikl", gates, power)
    for j, pair in enumerate(poses):
        matches = []
        for dy in (0, 23):
            for dx in (0, 23):
                exact = True
                for h, (i, a, b, d) in zip((1, 3), pair):
                    raw = predicted[h][
                        j, (row + b + dy) % N, (col + a + d * row + dx) % N
                    ]
                    exact &= np.array_equal(
                        np.floor(raw * 7776 + 0.5), np.rint(frames[i] * 7776)
                    )
                if exact:
                    matches.append((dx, dy))
        assert len(matches) == 1
    print("All 10 scans match after resolving the half-period shifts")
    return state


def layers(volume):
    data = f"{volume:08192b}"[::-1]
    return [
        [data[j : j + 32] for j in range(i, i + 1024, 32)]
        for i in range(0, len(data), 1024)
    ]


def main(root):
    from inspect_plate import read_plate

    views = [read_plate(p) for p in sorted(root.glob("pupil_*.png"))]
    frames = np.array([read_detector(root / f"scan_{i:02d}.png") for i in range(1, 11)])
    state = solve(
        views,
        frames,
        relay_map(root / "relay.png"),
        json.loads(Path(sys.argv[2]).read_text()),
    )
    (root / "answer.json").write_text(
        json.dumps({"layers": layers(state)}, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
