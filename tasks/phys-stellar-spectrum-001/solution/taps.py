"""Identify the electronic feedback filters from local delayed signal subspaces."""

import numpy as np


def remove(frames):
    t, n, _, k = frames.shape
    taps = [
        frames,
        np.roll(frames, -1, 1),
        np.roll(frames, -1, 2),
        np.roll(frames, (1, 1), (1, 2)),
        np.roll(frames, 1, 0),
    ]
    buf = np.concatenate([v.reshape(t, -1, k).transpose(1, 0, 2) for v in taps], axis=2)
    del taps
    parts = []
    gaps = []
    from lags import detect

    extra = np.empty((n * n, t, k))
    for block, lag in zip(np.array_split(buf, 24), np.array_split(extra, 24)):
        lag[:] = detect(block)
        block = np.concatenate([block, lag], axis=2)
        gram = block.transpose(0, 2, 1) @ block
        val, vec = np.linalg.eigh(gram)
        gaps.append(np.max(val[:, 6] / val[:, 7]))
        parts.append(vec[:, :, :7].copy())
    print("feedback gap", max(gaps))
    lin = np.concatenate(parts).reshape(n * n, 6, k, 7).transpose(0, 3, 1, 2)
    del gram, val, vec, parts
    from bank import layout

    v = lin.transpose(0, 2, 3, 1)
    coeff = layout(v[:, 0], v[:, 1:].reshape(-1, 5 * k, 7))
    z = buf[:, :, :k] + buf[:, :, k:] @ coeff[:, : 4 * k] + extra @ coeff[:, 4 * k :]
    return z.transpose(1, 0, 2).reshape(t, n, n, k)
