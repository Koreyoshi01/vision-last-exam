"""Two beam shaping stacks and an oblique polarimetric survey."""

import numpy as np
from PIL import Image

D, H, W = 26, 15, 16
PITCH = 14
SIDE = (H * PITCH + 24, W * PITCH + 24)
SLOPES = [
    (v, u) for v in [-2, -1, 0, 1, 2] for u in [-2, -1, 0, 1, 2] if (v, u) != (0, 0)
]


def stages(seed=554601):
    return 2 * np.random.default_rng(seed).integers(0, 2, (2, D, H, W)) - 1


def waveplate(states):
    # Transfer of columns of the identity, each a complex field.
    m = np.eye(H * W).reshape(H, W, -1)
    for t, b in enumerate(states):
        m = m * np.exp(1j * (0.9 + 0.025 * t) * b[:, :, None])
        m = np.fft.fft2(m, axes=(0, 1), norm="ortho")
    return m.reshape(H * W, H * W)


def inspect(states, seed=554601, arm=0):
    allowed = np.flatnonzero(np.gcd(np.arange(120), 240) == 1)
    gap = np.sort(
        np.random.default_rng([78105, seed, arm]).choice(allowed, D, replace=False)
    )
    y, x = np.indices((H, W))
    results = []
    for v, u in SLOPES:
        p = np.zeros((H, W, 3))
        p[:, :, 2] = 1
        for t, layer in enumerate(states):
            q = layer[(y + gap[t] * v) % H, (x + gap[t] * u) % W]
            a = 0.31 + 1.73 * t + 0.141 * t * t
            axis = np.array([np.cos(a), np.sin(a), 0.0])
            phi = (1.13 + 0.64 * np.cos(0.76 * t + 0.4)) * q
            p = (
                np.cos(phi[:, :, None]) * p
                + np.sin(phi[:, :, None]) * np.cross(axis, p)
                + (1 - np.cos(phi[:, :, None])) * axis * (p @ axis)[:, :, None]
            )
        results.append(np.rint(4095.5 * (p + 1)).astype(int))
    return np.array(results).reshape(len(SLOPES), H * W, 3)


def observe(root, seed=554601):
    bits = stages(seed)
    out = []
    for arm, b in enumerate(bits):
        out.append(waveplate(b))
        survey(root, arm, inspect(b, seed, arm), seed)
    return out


def survey(root, arm, stokes, seed):
    rng = np.random.default_rng([58175, arm, seed])
    n = H * W
    y, x = np.indices((H, W)).reshape(2, -1)
    nominal = np.c_[x, y] * PITCH + 18.5
    read = (rng.integers(0, 6, (n, 1)) + rng.choice([1, -1], (n, 1)) * np.arange(6)) % 6
    q = np.concatenate((stokes, 8191 - stokes), axis=-1)
    # Two alignment fibers fix the origin and the positive directions.
    feed = np.r_[0, W + 1, rng.permutation(np.setdiff1d(np.arange(n), [0, W + 1]))]
    q = q[:, feed[:, None], read]
    # The analyzer scans 24 slopes continuously. A three-sample buffer
    # averages detector levels before a common carousel sends them to display.
    wheel = np.random.default_rng([764911, seed])
    scan = np.random.default_rng([9677, seed]).permutation(len(stokes))
    raw = q[scan]
    levels = sum(np.roll(raw, j, axis=0) for j in range(3)) / 3.0
    for t, index in enumerate(wheel.permutation(len(stokes))):
        order = (wheel.integers(6) + wheel.choice([-1, 1]) * np.arange(6)) % 6
        display = levels[index][:, order]
        xy = nominal + rng.uniform(-1.05, 1.05, (n, 2))
        phi = rng.uniform(-0.19, 0.19, n)
        radii = rng.uniform(6.75, 7.65, n)
        gain = rng.uniform(12950, 15700, (n, 1))
        values = gain * (1 + 0.985 * (display - 4095.5) / 4095.5)
        image = np.zeros(SIDE)
        yi, xi = np.indices((32, 32))
        for i in range(n):
            angles = phi[i] + np.arange(6) * np.pi / 3
            pos = xy[i] + radii[i] * np.c_[np.cos(angles), np.sin(angles)]
            y0, x0 = PITCH * y[i] + 3, PITCH * x[i] + 3
            delta = np.stack([xi + x0, yi + y0], axis=-1)[:, :, None] - pos
            kernel = np.exp(-(delta**2).sum(-1) / (2 * 1.42**2))
            image[y0 : y0 + 32, x0 : x0 + 32] += kernel @ values[i]
        assert image.max() < 65535
        Image.fromarray(np.rint(image).astype(np.uint16)).save(
            root / f"probe_{arm}_{t:02d}.png"
        )
