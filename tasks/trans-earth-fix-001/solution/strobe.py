"""Register the port carousel and undo the rank-deficient exposure average."""

from itertools import product

import numpy as np


def cycle(data):
    t = np.eye(3)
    ports = np.vstack([t, -t])
    maps = np.array(
        [ports[(a + e * np.arange(3)) % 6] for e in [1, -1] for a in range(6)]
    )
    d = np.concatenate(data, axis=1) - 4095.5
    a = d.reshape(24, -1)
    n = np.linalg.norm(a, axis=1)
    b = (d[:, None] @ maps).reshape(24, len(maps), -1)
    corr = (b @ a.T).transpose(0, 2, 1) / n[:, None, None] / n[None, :, None]
    edges = corr.max(2)
    adj = (edges > 0.5) & (np.eye(24) == 0)
    assert np.all(adj.sum(0) == 2)
    route = [0]
    pose = [np.eye(3)]
    for _ in range(24):
        i = route[-1]
        j = next(k for k in np.flatnonzero(adj[i]) if k not in route[-2:])
        route.append(j)
        pose.append(maps[corr[j, i].argmax()] @ pose[-1])
    assert len(set(route)) == 24 and route[-1] == 0
    assert np.array_equal(pose[-1], pose[0])
    print(
        "neighbor and nonneighbor extremes",
        edges[adj].min(),
        edges[~(adj | np.eye(24, dtype=bool))].max(),
    )
    return [3 * ((v[route[:-1]] - 4095.5) @ np.array(pose[:-1]) + 4095.5) for v in data]


def integral(v):
    # Sum in each residue class is the same. Enforce this while rounding.
    u = v.reshape(8, 3, -1)
    best = np.rint(u).astype(int)
    for i in np.flatnonzero(np.ptp(best.sum(0), axis=0)):
        q, w = best[:, :, i], u[:, :, i]
        totals = q.sum(axis=0)
        assert np.ptp(totals) <= 2

        def trial(total):
            x = q.copy()
            for j, delta in enumerate(total - totals):
                step = np.sign(delta)
                x[((q - w)[:, j] * step).argsort()[: abs(delta)], j] += step
            return np.sum((x - w) ** 2), x

        best[:, :, i] = min(
            (trial(k) for k in range(totals.min(), totals.max() + 1)),
            key=lambda p: p[0],
        )[1]
    ans = best.reshape(v.shape)
    print(
        "max integrated residual",
        abs(v - ans).max(),
        "corrections",
        np.count_nonzero(ans != np.rint(v)),
    )
    assert np.all(np.ptp(best.sum(0), axis=0) == 0)
    return ans


def boxes(d):
    # d contains known offsets relative to the first sample of one class.
    # d_i . center = constant - |d_i|^2/2 + e_i with uniformly bounded e_i.
    h = 4095.5
    x = d - d.mean(0)
    inv = np.linalg.pinv(x)
    c = h - inv @ (0.5 * (d * d).sum(1))
    bound = abs(inv).sum(1) * (h * np.sqrt(3) / 2 + 3 / 8) + 1e-6
    low = np.ceil(c - bound).astype(int)
    high = np.floor(c + bound).astype(int)
    tests = np.array(list(product(*(range(l, r + 1) for l, r in zip(low, high)))))
    q = tests[:, None, :] + d
    z = abs(q - h)
    valid = (((z - 0.5) ** 2).sum(2) <= h * h) & (((z + 0.5) ** 2).sum(2) >= h * h)
    return tests[valid.all(1)]


def options(sums):
    delta = sums - np.roll(sums, 1, axis=0)
    paths = delta.reshape(8, 3, 240, 3).cumsum(0)
    paths -= paths[0].copy()
    out = []
    for i in range(240):
        a, b, c = [boxes(paths[:, k, i]) for k in range(3)]
        valid = set(map(tuple, c))
        offsets = np.array(
            [
                [x, y, sums[2, i] - x - y]
                for x in a
                for y in b
                if tuple(sums[2, i] - x - y) in valid
            ]
        )
        assert len(offsets), i
        rays = (paths[None, :, :, i, :] + offsets[:, None]).reshape(-1, 24, 3)
        assert (rays >= 0).all() and (rays <= 8191).all()
        assert np.all(sum(np.roll(rays, j, 1) for j in range(3)) == sums[:, i])
        out.append(rays)
    print("integer histories per lenslet", np.bincount(list(map(len, out))))
    return out
