"""Find the triangular lattice of shared intensity histories."""

import numpy as np


def candidates(q):
    # Screen for high squared subspace overlap before testing canonical angles.
    n = len(q)
    full = q.transpose(0, 2, 1).astype(np.float32).reshape(-1, q.shape[1])
    energies = np.zeros((n, n), "f")
    for start in range(0, n, 64):
        a = full[start * 9 : (start + 64) * 9]
        b = full[start * 9 :]
        g = (a @ b.T).reshape(len(a) // 9, 9, -1, 9)
        energies[start : start + 64, start:] = np.einsum("ijkl,ijkl->ik", g, g)
    energies = np.triu(energies, 1)
    energies += energies.T
    best = np.argpartition(energies, -16, axis=1)[:, -16:]
    mask = np.zeros((n, n), bool)
    mask[np.arange(n)[:, None], best] = True
    return np.where(np.triu(mask | mask.T, 1))


def links(x):
    z = x.transpose(1, 2, 0, 3).reshape(5041, -1, 9)
    q = np.linalg.qr(z)[0]
    a, b = candidates(q)
    adj = [set() for _ in q]
    scores = []
    for p in range(0, len(a), 1600):
        loc = slice(p, p + 1600)
        cross = q[a[loc]].transpose(0, 2, 1) @ q[b[loc]]
        scores.extend(np.linalg.svd(cross, compute_uv=False)[:, 0])
    scores = np.array(scores)
    hit = scores > 0.99999
    print("neighbor gap", scores[~hit].max(), scores[hit].min(), hit.sum())
    for i, j in zip(a[hit], b[hit]):
        adj[i].add(j)
        adj[j].add(i)
    # The overlap screen may omit weak candidates. A missing edge has
    # two deficient endpoints, so only such pairs need a second pass.
    weak = np.array([i for i, row in enumerate(adj) if len(row) < 6], int)
    print("vertices needing second pass", len(weak))
    for j, w in enumerate(weak):
        left = weak[:j]
        if len(adj[w]) == 6 or not len(left):
            continue
        cross = q[left].transpose(0, 2, 1) @ q[w]
        keep = np.linalg.svd(cross, compute_uv=False)[:, 0] > 0.99999
        for u in left[keep]:
            adj[u].add(w)
            adj[w].add(u)
    assert all(len(t) == 6 for t in adj)
    return adj


def register_grid(x, still):
    anchor = x[still]
    adj = links(anchor - anchor.mean(0))
    n = x.shape[1]

    def straight(a, b):
        # Continue across the vertex along the unique opposite edge.
        c, d = adj[a] & adj[b]
        (z,) = adj[b] - adj[a] - adj[c] - adj[d] - {a}
        return z

    def line(a, b):
        s = [a, b]
        for _ in range(n - 2):
            s.append(straight(*s[-2:]))
        assert straight(*s[-2:]) == a
        return s

    origin = 0
    first = min(adj[origin])
    second = min(adj[origin] & adj[first])
    grid = np.empty((n, n), int)
    grid[:, 0] = line(origin, first)
    grid[0, :] = line(origin, second)
    for i in range(1, n):
        for j in range(1, n):
            (z,) = (adj[grid[i - 1, j]] & adj[grid[i, j - 1]]) - {grid[i - 1, j - 1]}
            grid[i, j] = z
    assert len(np.unique(grid)) == n * n
    return x.reshape(len(x), n * n, 9)[:, grid]
