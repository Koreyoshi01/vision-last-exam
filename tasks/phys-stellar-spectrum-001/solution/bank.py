"""Infer the crossed pickup and bus couplings from their action on seven null directions."""

import numpy as np


def group(y):
    n = round(len(y) ** 0.5)
    # For a pair on one feed the columns lie in a common 16-D space.
    basis = np.linalg.qr(y)[0]
    ids = np.arange(n * n)
    result = []
    margins = []
    for i in range(n - 1):
        v = basis[ids[0]]
        inner = v.T @ basis[ids]
        sim = np.einsum("ijk,ijk->i", inner, inner)
        top = np.argpartition(-sim, n)
        picked = ids[top[:n]]
        margins.append([sim[top[:n]].min(), sim[top[n]]])
        result.append(picked)
        ids = ids[top[n:]]
    result = np.stack([*result, ids])
    print("feed margins", np.min(margins, 0)[0], np.max(margins, 0)[1])
    # Discover the bus direction by testing transversality to the feeds.
    indices = np.indices((n, n)).reshape(2, -1)
    candidates = np.array([[0, 1]] + [[1, i] for i in range(n)])
    labels = (candidates @ indices % n)[:, result]
    valid = (np.diff(np.sort(labels, axis=-1), axis=-1) == 1).all(axis=(1, 2))
    (choice,) = np.flatnonzero(valid)
    return np.take_along_axis(result, labels[choice].argsort(axis=1), axis=-1)


def align(x, y):
    n = len(y)
    # Compress to local 16-D coordinates at each feed.
    b = y.transpose(0, 2, 1, 3).reshape(n, 80, -1)
    e, v = np.linalg.eigh(b @ b.swapaxes(-1, -2))
    print("feed singular gap", e[:, -17].max(), e[:, -16].min())
    d = v[:, :, -16:]
    z = d.transpose(0, 2, 1)[:, None] @ y
    # Simultaneously align a subset of feeds using the right constraints.
    k = 8
    g = np.zeros((k * 16, k * 16))
    for i in range(n):
        X = x[:k, i].transpose(1, 0, 2).reshape(16, -1)
        # The row-space of the concatenation of E X_i is that of X.
        residual = np.eye(7 * k) - np.linalg.pinv(X) @ X
        work = (z[:k, i] @ residual.reshape(k, 7, -1)).reshape(16 * k, -1)
        g += work @ work.T
    e, v = np.linalg.eigh(g)
    print("bus singular gap", e[15], e[16])
    actions = v[:, :16].T.reshape(16, k, 16).transpose(1, 0, 2)
    shared = actions[:, None] @ z[:k]
    pinv = np.linalg.pinv(x[:k].transpose(1, 2, 0, 3).reshape(n, 16, -1))
    return shared.transpose(1, 2, 0, 3).reshape(n, 16, -1) @ pinv


def layout(x, y):
    order = group(y)
    X = x[order]
    Y = y[order]
    n = len(X)
    e = align(X, Y)

    # Estimate both banks in a common gauge, then enforce isometry.
    def polar(A):
        u, _, v = np.linalg.svd(A, full_matrices=False)
        return u @ v

    e = polar(e)
    b = Y.transpose(0, 2, 1, 3).reshape(n, 80, -1)
    for _ in range(4):
        m = (e[None] @ X).transpose(0, 2, 1, 3).reshape(n, 16, -1)
        d = 0.19 * polar(b @ m.swapaxes(-2, -1))
        projection = d[:, None].swapaxes(-2, -1) @ Y
        e = polar(np.sum(projection @ X.swapaxes(-2, -1), axis=0))
    M = d[:, None] @ e[None]
    print("feed residual", np.std(M @ X - Y), abs(M @ X - Y).max())
    result = np.empty((n * n, 80, 16))
    result[order] = M
    return result
