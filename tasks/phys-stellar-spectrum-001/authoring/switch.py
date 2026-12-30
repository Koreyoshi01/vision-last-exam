"""Two cascaded tritters with integer phase ramps."""

import numpy as np


def tritter(rng):
    while True:
        q, r = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        if abs(q).min() > 0.28 and np.linalg.cond(abs(q) ** 2) < 6:
            return q


def cascade(out, seed):
    rng = np.random.default_rng([657, seed])
    n = out.shape[1]
    sites = np.moveaxis(np.indices((n, n)), 0, -1)
    while True:
        freq = rng.integers(0, n, (4, 2))
        a, b, c, d = freq

        def diff(p, q):
            return np.array([p, -p, q, -q, p - q, q - p, 0 * p])

        keys = (diff(a, b)[:, None] + diff(c, d)) % n
        if np.unique(keys.reshape(-1, 2), axis=0).shape[0] == 49:
            break
    for f in np.split(freq, 2):
        out = out @ tritter(rng).T
        out[..., 1:] *= np.exp((2j * np.pi / n) * (sites @ f.T))
    return out
