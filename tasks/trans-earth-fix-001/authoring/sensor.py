"""Reversible fixed-point electronics after the sky and pilot ADCs."""

import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from PIL import Image

DIMS = (60, 80, 96)
DEPTHS = (7, 8, 8)
ANGLES = np.array([-0.69, -0.53, -0.39, 0.39, 0.53, 0.69])


def pulses():
    # Start with an exact uniform duty cycle on each line. Moving two
    # point pulses is safe if it leaves all line occupancy limits intact.
    rng = np.random.default_rng(112357)
    n, m, p = DIMS
    q = (
        np.arange(m)[None, :] + (np.arange(n) // 10 * 16 + np.arange(n) % 10)[:, None]
    ) % p
    b = np.zeros((n, p), int)
    c = np.zeros((m, p), int)
    b[np.arange(n)[:, None], q] = 1
    c[np.arange(m)[None, :], q] = 1
    q = q.tolist()
    b = b.tolist()
    c = c.tolist()
    for i, j, k, l in zip(
        *[rng.integers(d, size=1600000).tolist() for d in [n, m, n, m]]
    ):
        a = q[i][j]
        u = q[k][l]
        if (i != k and (b[i][u] or b[k][a])) or (j != l and (c[j][u] or c[l][a])):
            continue
        b[i][a] = b[k][u] = c[j][a] = c[l][u] = 0
        b[i][u] = b[k][a] = c[j][u] = c[l][a] = 1
        q[i][j], q[k][l] = u, a
    return (np.array(q) + 1) * rng.choice([-1, 1], size=(n, m))


def stages(n, d, rng):
    # Keep a number of independent input taps on each side of a coupler.
    levels = []
    w = np.eye(n)
    for level in range(d):
        for _ in range(1000):
            a, b = np.sort(rng.permutation(n).reshape(2, -1), axis=0)
            z = abs(w)
            threshold = [1, 2, 2, 3, 4, 6, 7, 4][level]
            if np.min(((z[a] > 0.01) & (z[b] < 1e-6)).sum(1)) < threshold:
                continue
            if np.min(((z[b] > 0.01) & (z[a] < 1e-6)).sum(1)) < threshold:
                continue
            break
        else:
            raise ValueError((n, level))
        p = rng.choice(ANGLES, size=n // 2)
        c, s = np.cos(p)[:, None], np.sin(p)[:, None]
        w[a], w[b] = c * w[a] - s * w[b], s * w[a] + c * w[b]
        levels.append((a, b, p))
    return levels


@lru_cache(maxsize=2)
def setup(seed):
    rng = np.random.default_rng(seed)
    modules = [stages(n, d, rng) for n, d in zip(DIMS, DEPTHS)]
    order = rng.permutation(np.repeat(np.arange(3), DEPTHS))
    lines = [(rng.permutation(n), rng.choice([-1, 1], size=n)) for n in DIMS]
    clocks = [
        (
            rng.choice([-1, 1], size=(60, 1)) * np.arange(n)
            + rng.integers(n, size=(60, 1))
        )
        % n
        for n in DIMS[1:]
    ]
    return modules, order, lines, clocks


def readout(values, seed):
    modules, order, lines, (j, k) = setup(seed)
    data = values.reshape(DIMS).astype(float)
    depth = [0, 0, 0]
    for i in order:
        a, b, p = modules[i][depth[i]]
        depth[i] += 1
        y = np.moveaxis(data, i, 0)
        u = np.tan(p / 2)[:, None, None]
        v = np.sin(p)[:, None, None]
        y[a] -= np.rint(u * y[b])
        y[b] += np.rint(v * y[a])
        y[a] -= np.rint(u * y[b])
    for i, (pos, polarity) in enumerate(lines):
        y = np.moveaxis(data, i, 0)
        y[:] = y[pos] * polarity[:, None, None]
    output = data[np.arange(60)[:, None, None], j[:, :, None], k[:, None, :]].reshape(
        480, 960
    )
    assert output.min() >= -32768 and output.max() < 32768
    return (output + 32768).astype(np.uint16)


def calibrate(assets, seed=192587):
    pos = pulses()
    source = np.zeros(DIMS)
    source[np.arange(60)[:, None], np.arange(80)[None, :], abs(pos) - 1] = (
        30000 * np.sign(pos)
    )
    (Path(assets) / "sensor.json").write_text(
        json.dumps(pos.tolist(), separators=(",", ":")) + "\n"
    )
    Image.fromarray(readout(source, seed)).save(Path(assets) / "sensor.png")


def encode(pixels, seed=192587):
    q = pixels.astype(float) - 32768
    q[:, 1:] = q[:, 1:] - q[:, :-1]
    return readout(q, seed)
