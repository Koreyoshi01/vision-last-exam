"""Cyclically scanned detector electronics with delayed spatial and current feedback."""

import numpy as np


def taps(frames, p, q):
    limit = np.tanh(frames)
    return [
        np.roll(frames, -1, 1),
        np.roll(frames, -1, 2),
        np.roll(frames, (1, 1), (1, 2)),
        np.roll(frames, 1, 0),
        np.tanh(
            np.roll(frames, 2, 0) + p * np.roll(limit, 3, 0) + q * np.roll(limit, 4, 0)
        ),
    ]


def receive(incident, seed):
    rng = np.random.default_rng([seed, 739])
    n = incident.shape[1]
    cols = incident.shape[-1]
    while True:
        pattern = rng.integers(0, n, (2, 2))
        if np.linalg.det(pattern).round() % n:
            break
    rows, bank = pattern @ np.indices((n, n)).reshape(2, -1) % n
    # Each column bus has a separate assignment of pickup coils to feed lines.
    feed = rng.uniform(size=(n, n)).argsort(axis=1)[bank, rows]
    d = np.linalg.qr(rng.normal(size=(n, 5 * cols, cols)))[0] * 0.19
    e = np.linalg.qr(rng.normal(size=(n, cols, cols)))[0]
    coeff = (d[feed] @ e[bank]).reshape(n * n, 5, cols, cols)
    p, q = rng.uniform(-0.68, 0.68, (2, n, n, 1))
    frames = incident

    def update(z):
        out = incident.copy().reshape(len(z), n * n, cols).transpose(1, 0, 2)
        for st, m in zip(taps(z, p, q), coeff.transpose(1, 0, 2, 3)):
            out -= st.reshape(len(z), n * n, cols).transpose(1, 0, 2) @ m
        return out.transpose(1, 0, 2).reshape(z.shape)

    for _ in range(27):
        frames = update(frames)
    assert np.max(abs(update(frames) - frames)) < 2e-10
    return frames
