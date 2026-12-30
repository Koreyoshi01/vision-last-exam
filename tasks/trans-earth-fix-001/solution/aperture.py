"""Triangulate event separations from two irregular two-dimensional apertures."""

from itertools import permutations

import numpy as np
from demix import maps

PERIOD = 1080
TURN = 2j * np.pi


def common(u, v):
    """Find the most repeated two-dimensional displacement from u to v."""
    delta = v[None, :] - u[:, None]
    bins = delta[..., 0] * (1 + np.ptp(delta[..., 1])) + delta[..., 1]
    key, n = np.unique(bins, return_counts=True)
    i, j = np.where(bins == key[np.argmax(n)])
    assert np.all(delta[i, j] == delta[i[0], j[0]])
    return i, j


def pairs(a, b, u, v):
    # Connected components of a bipartite graph on couplers. Each
    # matched tap is one edge. Preserve all six dimensions per side.
    i, j = common(u, v)
    g, h = i // 3, j // 3
    xy = np.zeros((80, 80), int)
    xy[g, h] = 1
    rows, cols = np.where(xy @ xy.T)
    r, c = rows[rows < cols], cols[rows < cols]
    source = np.c_[r, c]
    target = np.where(xy[r])[1].reshape(-1, 2)
    assert np.all(xy[c] == xy[r])
    aa = a[source].reshape(len(r), 6, -1)
    bb = b[target].reshape(len(r), 6, -1)
    return maps(aa, bb, 1)[0]


def joined(a, b, u, v):
    """Compose two local anti-linear maps with one inter-arm map."""
    ra = pairs(a, a.conj(), -u, u)
    rb = pairs(b, b.conj(), -v, v)
    t = pairs(a, b, u, v)
    ca = ra @ t.conj()
    cb = t @ rb
    # Both ca and cb are diagonal in the same congruence basis.
    x = ca @ np.linalg.inv(ca.conj().T)
    y = cb @ np.linalg.inv(cb.conj().T)
    z = ca @ np.linalg.inv(cb)
    z /= np.linalg.norm(z) / np.sqrt(len(z))
    best = 0
    basis = None
    for phase in np.exp(TURN * np.arange(8) / 8):
        roots, w = np.linalg.eig(x + phase * y + 0.7 * phase**3 * z)
        sep = np.min(np.abs(roots[:, None] - roots) + np.eye(len(z)))
        if sep > best:
            best, basis = sep, w
    if basis is None:
        raise ValueError("No distinct joint spectrum")
    return a @ basis, b @ np.linalg.inv(basis).T


def fold(x):
    return x - np.rint(x)


def longitudinal(h, u):
    # Port products register only one coordinate, with many aliases.
    n = len(u) // 2
    weight = np.gcd.reduce((u - u[0]).ravel())
    t = u // weight
    q = np.angle(h.prod(1)) / (2 * np.pi)
    i, j = np.where(np.triu(np.ones((n, n)), 1))
    i, j = np.r_[i, i + n], np.r_[j, j + n]
    d = t[i] - t[j]
    good = np.flatnonzero(d > 0)
    good = good[np.argsort(d[good])]
    delta = fold(q[i[good]] - q[j[good]])
    order = d[good]
    start = np.searchsorted(order, 32)
    scale = order[start]
    x = (delta[start, :, None] + np.arange(scale)) / scale
    # Evaluate a sample of long differences and take the best match.
    e = fold(x[:, :, None] * order[::50] - delta[::50].T[:, None, :])
    fine = x[np.arange(len(x)), (e**2).sum(-1).argmin(1)]
    for _ in range(2):
        res = fold(delta - order[:, None] * fine)
        fine += (order @ res) / (order @ order)
    assert abs(res).max() < 0.08
    return fine / weight, weight


def offsets(a, b, u, v):
    uv = np.vstack([u, v]).reshape(-1, 3, 2)
    assert not uv.sum(1)[:, 1].any()
    z = np.vstack([a, b])
    z = z / z[:, :, :1]
    z /= abs(z)
    x, weight = longitudinal(z, uv[:, :, 0].sum(1))
    # Compare relative phases, independent of any common column gain.
    perms = np.array(list(permutations(range(3))))
    phase = np.angle(z) / (2 * np.pi)
    dif = phase[:, perms[:, :2]] - phase[:, perms[:, 2:]]
    vectors = uv[:, :2] - uv[:, 2:]
    taps = uv[:, perms[:, 0]] - uv[:, perms[:, 1]]
    # Pick short transverse baselines to enumerate candidate offsets,
    # leaving longer baselines for rejection and precision.
    options = np.stack(
        np.where((abs(taps[:, :, 1]) > 1000) & (abs(taps[:, :, 1]) < 6000)), axis=1
    )
    options = options[taps[options[:, 0], options[:, 1], 1] > 0]
    options = options[np.argsort(taps[options[:, 0], options[:, 1], 1])]
    checks = np.argsort(np.linalg.norm(vectors, axis=(1, 2)))
    positions = np.zeros((len(x), 2))
    for k in range(1, len(x)):
        for g, t in options[:8]:
            dx, dy = taps[g, t]
            xx = x[k] + np.arange(weight) / weight
            obs = phase[g, perms[:, 0], k] - phase[g, perms[:, 1], k]
            yy = (obs[None, :, None] - dx * xx[:, None, None] + np.arange(dy)) / dy
            pp = np.column_stack(
                (np.broadcast_to(xx[:, None, None], yy.shape).ravel(), yy.ravel())
            )
            for j in checks[:9]:
                if j == g:
                    continue
                err = fold((pp @ vectors[j].T)[:, None, :] - dif[j, :, :, k])
                mask = np.any((err**2).sum(axis=-1) < 0.02**2, axis=1)
                pp = pp[mask]
                if len(pp) <= 1:
                    break
            if len(pp) != 1:
                continue
            point = pp[0]
            for _ in range(4):
                err = fold(dif[:, :, :, k] - (vectors @ point)[:, None])
                e = err[np.arange(len(uv)), (err**2).sum(-1).argmin(1)]
                w = np.minimum(1.0, 0.002 / np.maximum(abs(e), 1e-12))
                p = (w[..., None] * vectors).reshape(-1, 2).T
                point += np.linalg.solve(p @ vectors.reshape(-1, 2), p @ e.ravel())
            if np.max(np.abs(e)) < 0.08:
                positions[k] = point
                break
        else:
            raise ValueError(("unwrapping", k))
    return fold(positions) * PERIOD


def combinations(z):
    """Remove three-port coupling up to node-local gains and permutations."""
    n, _, r = z.shape
    tx = z.conj()[:, :, None, :] * z[:, None, :, :]
    # Q in the nullspace iff all measured quadratic forms vanish in Q.
    _u, s, w = np.linalg.svd(
        tx.reshape(n, 9, r).transpose(0, 2, 1), full_matrices=False
    )
    assert np.max(s[:, 7] / s[:, 6]) < 0.1
    h = w[:, -2:, :].conj().reshape(n, 2, 3, 3)
    # Choose a combination away from singularity.
    h0, h1 = h[:, 0], h[:, 1]
    alpha = np.arange(7) * np.pi / 7
    opts = h0[None, :, :] + np.exp(2j * alpha)[:, None, None, None] * h1
    i = np.argmax(abs(np.linalg.det(opts)), axis=0)
    q = opts[i, np.arange(n)]
    basis = np.linalg.eig(np.linalg.solve(q, h1)).eigenvectors
    return np.linalg.solve(basis, z)


def locate(x, y, uv):
    a, b = joined(x, y, *uv)
    xa, xb = combinations(a), combinations(b)
    return offsets(xa, xb, *uv)
