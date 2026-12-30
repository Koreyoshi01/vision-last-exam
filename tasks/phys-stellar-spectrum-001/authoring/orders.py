"""Two optical orders with a fixed periodic transfer error."""

import numpy as np


def cycle(u, seed):
    rng = np.random.default_rng([seed, 6675])
    n = len(u)
    h = rng.integers(138, 252, (n, 1, 1)) + 0.25
    a, b = rng.uniform(-1.15, 1.15, (2, 9))
    slope = rng.uniform(0.76, 1.02, u.shape[1:])
    dark = rng.uniform(0.03, 0.21, u.shape[1:])
    w = 1.98 * (slope * u + dark)
    phase = h * w
    for j in range(1, 10):
        phase += a[j - 1] * np.sin(j * w) + b[j - 1] * np.cos(j * w)
    offset, step = rng.integers(0, 67, (2, 2))
    for t in range(8, n):
        delay = offset + (t - 8) * step
        phase[t] += rng.integers(13, 28) * np.roll(w[t - 1], tuple(delay), axis=(0, 1))
    secondary = [
        np.roll(f, tuple(d), axis=(0, 1))
        for f, d in zip(phase + w, rng.integers(67, size=(n, 2)))
    ]
    return np.exp(1j * np.concatenate([phase, rng.permutation(secondary)]))
