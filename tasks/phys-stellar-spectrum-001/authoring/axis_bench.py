"""Mode-sorter calibration exposures."""

import numpy as np
from PIL import Image
from scipy.optimize import linear_sum_assignment

N = 67
M = 27


def edge_list():
    return [(i, (i + d) % M) for d in (1, 2) for i in range(M)] + [
        (i, i + 13) for i in range(13)
    ]


def groups():
    edges = edge_list()
    return [[k for k, e in enumerate(edges) if i in e] for i in range(M)]


def echoes(rng):
    allowed = np.ones((M, M), bool)
    np.fill_diagonal(allowed, False)
    for i, j in edge_list():
        allowed[i, j] = allowed[j, i] = False
    for _ in range(1000):
        r = np.arange(M)
        h = linear_sum_assignment(rng.uniform(size=(M, M)) + 100 * (~allowed))[1]
        if not allowed[r, h].all() or (h[h] == r).any():
            continue
        tmp = allowed.copy()
        tmp[r, h] = tmp[h, r] = False
        ok = tmp & tmp[h]
        j = linear_sum_assignment(rng.uniform(size=(M, M)) + 100 * (~ok))[1]
        if not ok[r, j].all():
            continue
        idx = np.stack([r, h, j], 1)
        t = np.zeros((M, M))
        t[r[:, None], idx] = 1
        overlaps = t @ t.T
        np.fill_diagonal(overlaps, 0)
        if overlaps.max() > 1:
            continue
        t[r[:, None], idx[:, 1:]] = rng.uniform(0.32, 0.59, (M, 2))
        if np.linalg.svd(t, compute_uv=False)[-1] > 0.18:
            return t
    raise ValueError("No schedule")


def bench(folder, seed):
    rng = np.random.default_rng([75564, seed])
    pixel = np.random.default_rng([608712, seed]).uniform(0.6, 1.4, (N, N))
    pixel = np.triu(pixel) + np.triu(pixel, 1).T
    axes = []
    for h in range(2):
        q = rng.normal(size=(N, N))
        q[:, 0] = 1
        U = np.linalg.qr(q)[0]
        U[:, 0] = 1 / np.sqrt(N)
        axes.append(U)
        mix = echoes(rng)
        ps = np.array([U[:, g] @ U[:, g].T for g in groups()])
        energy = mix @ (ps.reshape(M, -1) ** 2)
        energy *= pixel.ravel()
        img = np.rint(120000 * np.sqrt(energy.reshape(M * N, N)))
        assert img.max() < 65536
        if folder is not None:
            Image.fromarray(img.astype(np.uint16)).save(folder / f"axis_{h}.png")
    return np.array(axes)


def axis_transform(X, basis):
    return basis[0].T @ X @ basis[1]


def inverse_transform(X, basis):
    return basis[0] @ X @ basis[1].T
