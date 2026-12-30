"""Invert state-dependent ray paths through overlapping two-row projections."""

import cv2
import numpy as np
from labels import calibrations, cycle, order


def relay_map(path):
    im = cv2.imread(str(path))
    n, _, _, pos = cv2.connectedComponentsWithStats(
        cv2.inRange(im, (190, 190, 190), (255, 255, 255))
    )
    assert n == 1025
    ij = np.rint((pos[1:] - 53) / 50).astype(int)
    u, v = (pos[1:] - (50 * ij + 53)).T
    labels = np.rint(np.arctan2(v, u) * 16 / np.pi).astype(int) % 32
    err = np.hypot(
        u - 16 * np.cos(labels * np.pi / 16), v - 16 * np.sin(labels * np.pi / 16)
    )
    print("Relay chart max spot error", err.max())
    assert err.max() < 0.5
    perm = np.full((32, 32), -1)
    perm[ij[:, 1], ij[:, 0]] = labels
    assert np.all(np.sort(perm) == np.arange(32))
    return perm.astype(np.uint8)


def signatures(guide):
    # A row represents all possible incident modes at one two-cell-wide site.
    words = np.arange(65536, dtype=np.uint16)[:, None]
    modes = np.broadcast_to(np.arange(32, dtype=np.uint8), (65536, 32)).copy()
    phase = np.zeros_like(modes)
    for t, perm in enumerate(guide):
        hit = ((words >> (2 * (t % 8) + (modes >> 4))) & 1).astype(np.uint8)
        modes ^= hit
        phase += modes % 3
        modes = perm[modes]
    return (phase % 3).reshape(65536, 4, 8)


def trits(a):
    return np.asarray(a, dtype=np.int32) @ (3 ** np.arange(a.shape[-1], dtype=np.int32))


def forward(sig):
    seq = np.empty((512, 16), int)
    for k in range(16):
        for n in range(32 if k < 6 else 16):
            rows = np.asarray(list(cycle(n, k))) // 16
            a = sig[rows, k].astype(int)
            seq[rows, k] = a - np.roll(a, -1)
    seq = seq.ravel()
    q = np.arange(124)
    checks = seq[(103 * q + 19) % 8192] + seq[(221 * q + 817) % 8192] + q
    q = np.arange(80)
    phase = sig.astype(int)
    extra = (
        phase[(37 * q + 4) % 512, q % 32]
        - phase[(121 * q + 831) % 512, 16 + (13 * q + 2) % 16]
    )
    return np.concatenate((seq, checks, extra)) % 3


def integrate(obs):
    from labels import cycle

    phases = np.zeros((512, 16), int)
    for k in range(16):
        for j in range(32 if k < 6 else 16):
            value = 0
            for a in cycle(j, k):
                phases[a // 16, k] = value
                value = (value - obs[a]) % 3
            assert value == 0
    return phases


def recover(sig, obs, taps):
    base = integrate((obs - forward(taps)) % 3)
    codes = sig[:, :16].astype(int)
    suffix = trits(codes[:, 6:])
    offsets = np.argsort(suffix)
    hist = np.bincount(suffix, minlength=3**10)
    pos = hist.cumsum() - hist
    states = np.arange(len(sig))

    # Sites sharing two line origins have a known ten-trit difference.
    def compatible(a, b):
        tag = trits((codes[:, 6:] + base[b, 6:] - base[a, 6:]) % 3)
        n = hist[tag]
        x = np.repeat(states, n)
        y = offsets[np.repeat(pos[tag] - (n.cumsum() - n), n) + np.arange(len(x))]
        return trits((codes[x, :6] - base[a, :6]) % 3) * 729 + trits(
            (codes[y, :6] - base[b, :6]) % 3
        )

    from scipy.sparse import csr_matrix

    edges = {}
    for y in range(16):
        for d in range(8):
            z = 16 + (y + 2 * d) % 16
            possible = np.ones(729**2, bool)
            for c in (d, d + 8):
                possible &= (
                    np.bincount(compatible(16 * y + c, 16 * z + c), minlength=729**2)
                    > 0
                )
            edges[y, z] = csr_matrix(possible.reshape(729, 729))
    counts = [m.nnz for m in edges.values()]
    print("Pairs per edge", min(counts), max(counts))
    allowed = np.ones((32, 729), bool)
    for y0 in (0, 1):
        # Eliminate each of the eight lower rows separately. Every
        # upper pair must admit a common lower state in each relation.
        support = {}
        for y in range(y0 + 2, 16, 2):
            poss = np.ones((729, 729), bool)
            for z in range(16 + y0, 32, 2):
                poss &= (edges[y0, z] @ edges[y, z].T).toarray()
            support[y] = poss
            allowed[y0] &= poss.any(axis=1)
        for y, poss in support.items():
            allowed[y] &= poss[allowed[y0]].any(axis=0)
        for z in range(16 + y0, 32, 2):
            for y in range(y0, 16, 2):
                allowed[z] &= edges[y, z][allowed[y]].toarray().any(axis=0)
    print("Row domains after common-neighbor tests", allowed.sum())
    assert np.all(allowed.sum(axis=1) == 1)
    row_origin = np.argmax(allowed, axis=1)[:, None] // 3 ** np.arange(6) % 3
    base[:, :6] = (base[:, :6] + np.repeat(row_origin, 16, axis=0)) % 3
    h = trits(codes[:, :6])
    groups = [np.flatnonzero(h == j) for j in range(729)]
    sites = [groups[tag] for tag in trits(base[:, :6])]
    print("Candidates with row offsets", min(map(len, sites)), max(map(len, sites)))
    # Intersect attainable vertical origins along each column. Then do
    # the same for diagonal origins, accounting for both wrap directions.
    for d in (0, 1):
        size = []
        for x in range(16):
            col = [i // 16 for i in cycle(x, 6 + 5 * d)]
            sl = slice(6 + 5 * d, 11 + 5 * d)
            tags = [trits((codes[sites[j], sl] - base[j, sl]) % 3) for j in col]
            keep = set.intersection(*(set(t) for t in tags))
            assert keep
            for j, t in zip(col, tags):
                sites[j] = sites[j][np.isin(t, list(keep))]
                size.append(len(sites[j]))
        print("Domains after family", d + 2, min(size), max(size))
    from itertools import product

    solutions = []
    for words in product(*sites):
        words = np.asarray(words)
        if np.array_equal(forward(sig[words] + taps), obs):
            solutions.append(words)
    (answer,) = solutions
    print("Complete solutions after cross-mode traversals", len(solutions))
    return answer


def volume(words):
    out = 0
    for j, word in enumerate(words):
        for z in range(8):
            out |= ((int(word) >> (2 * z)) & 3) << (1024 * z + 2 * j)
    return out


def tomography(channels, orders, guide, taps):
    (ports, idx, labels), plate = order(channels, orders)
    bank = 4 * ports + np.arange(len(ports)) % 4
    (x,) = calibrations(bank, labels)
    obs = (x[bank] + x[256 + bank] * labels) % 3
    sig = signatures(guide).reshape(65536, 32)
    words = recover(sig, obs, taps)
    phase = forward(sig[words] + taps)
    pred = (x[bank + 256] * (phase - x[bank])) % 3
    for p, k, r, j in zip(ports, idx, pred, bank):
        u, v, _, _ = channels[p][k]
        c, levels = plate[p]
        d = (c @ [u, v, u * v] + levels[j % 4][r]) % 16
        assert orders[p][k] == d
        orders[p][k] = d
    return volume(words)
