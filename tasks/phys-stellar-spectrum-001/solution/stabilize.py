"""Locate active deflections and undo their action on coherency measurements."""

import numpy as np


def steady(x):
    center = x.mean(axis=(1, 2))
    dist = np.linalg.norm(center - np.median(center, axis=0), axis=1)
    print("stationary boundary", np.sort(dist)[101:106])
    return dist.argsort()[:104]


def undo(x, still, ax, move):
    n = x.shape[1]
    sites = np.moveaxis(np.indices((n, n)), 0, -1)
    active = np.setdiff1d(np.arange(len(x)), still)
    maps = x[active]
    freq = np.linalg.norm(np.fft.fft2(maps, axes=(1, 2)), axis=-1)
    freq[:, 0, 0] = 0
    val = np.sort(freq.reshape(len(active), -1))
    print("deflection margin", val[:, -1].min(), val[:, -3].max())
    for i, f in zip(active, freq):
        a = x[i]
        k = np.unravel_index(f.argmax(), f.shape)
        phase = 2 * np.pi / n * (sites @ k)
        coeff = np.stack([np.ones_like(phase), np.cos(phase), np.sin(phase)], axis=-1)
        obs = (a[:, :, :, None] * coeff[:, :, None, :]).reshape(n, n, 27)
        design = []
        start = ax[:, :, :, 0, None] * obs[:, :, None, :]
        for m, offset in enumerate(move, 1):
            end = ax[:, :, :, m, None] * obs[:, :, None, :]
            pair = start - np.roll(end, tuple(offset), axis=(0, 1))
            design.append(pair.reshape(n * n, -1))
        M = np.vstack(design)
        e, U = np.linalg.eigh(M.T @ M)
        if i == active[0]:
            print("deflector spectrum", e[:5])
        assert e[0] < 1e-3 * e[1]
        B = U[:, 0].reshape(9, 9, 3)
        det = np.linalg.det(B[:, :, 0] + B[:, :, 1])
        x[i] = (obs @ B.reshape(9, -1).T) / (np.sign(det) * abs(det) ** (1 / 9))
    return x
