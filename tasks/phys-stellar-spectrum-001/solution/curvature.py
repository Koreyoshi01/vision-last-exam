"""Find shared profiles before any orientation, time or dispersion labels are known."""

import itertools
from math import comb

import numpy as np

P = 67
O = 8
S, R = np.indices((P, P))[::-1].reshape(2, -1)
T = np.arange(P)
INV = np.array([0] + [pow(i, -1, P) for i in T[1:].tolist()])
COUNT_INV = INV[2500 % P]
POW = np.array([[pow(x, i, P) for x in range(P)] for i in range(O * 2 + 1)])
K = 35
N = K * (P - 1) * P


def moments(plane, surface):
    # Recover v for each candidate deflector row. Axis order bank, v, s.
    v, s = R.reshape(P, P), S.reshape(P, P)
    bank = np.arange(K)[:, None, None]
    x = (s + surface[bank, v, 0]) % P
    strips = plane[(v + surface[bank, x, 1]) % P, x]
    # m[bank,i,j] = sum v^i s^j. All floating products here are
    # integer sums far below 2^53. Reduce to residues before the next step.
    m = (POW.astype(float) @ strips @ POW[: O + 1].T).astype(np.int64) % P

    # Compute mixed moments of u=s-alpha*v^2 and v.
    def expand(d, terms, powers):
        weights = [comb(d, k) for k in range(d + 1)]
        return (
            np.stack(terms, -1) @ (np.array(weights)[:, None] * powers[: d + 1])
        ) % P

    uv = {}
    for d in range(O + 1):
        for j in range(O + 1 - d):
            uv[d, j] = expand(
                d, [m[:, j + 2 * k, d - k] for k in range(d + 1)], POW[:, ::-1][:, :-1]
            )
    # For each direction u+lambda*v. Include the special direction v only
    # once per bank because alpha has no effect on it.
    raw = [None]
    for d in range(1, O + 1):
        along = expand(d, [uv[d - k, k] for k in range(d + 1)], POW)
        raw.append(np.concatenate([along.ravel(), m[:, d, 0]]))
    return raw


def invariant(plane, surface):
    raw = moments(plane, surface)
    # Translate each profile to zero centroid and divide out the common
    # dilation by a ratio of successive nonzero centered moments.
    raw[0] = 2500 % P
    origin = -raw[1] * COUNT_INV % P
    sig = np.zeros(len(origin), dtype=np.int64)
    factor = np.zeros_like(sig)
    central = {}
    for d in range(2, O + 1):
        centered = (
            sum(comb(d, k) * raw[d - k] * POW[k, origin] for k in range(d + 1)) % P
        )
        if d > 2:
            previous = central[d - 1]
            change = (factor == 0) & (previous != 0) & (centered != 0)
            factor[change] = previous[change] * INV[centered[change]] % P
        central[d] = centered
    for d in range(2, O + 1):
        sig = sig * P + central[d] * POW[d, factor] % P
    return sig


def coordinates(alpha, bank, surface):
    a, b = surface[bank].T
    v = (R - b[S]) % P
    return np.stack([(S - a[v] - alpha * v**2) % P, v], 1)


def unpack(k, counts, surface):
    i, j = divmod(int(k), N + K)
    if j >= N:
        alpha, bank, q = 0, j - N, np.array([0, 1])
    else:
        item, m = divmod(j, P)
        b, a = divmod(item, P - 1)
        alpha, bank, q = a + 1, b, np.array([1, m])
    uv = coordinates(alpha, bank, surface)
    flat = counts[i].ravel()
    uv = (uv - flat @ uv * COUNT_INV) % P
    h = np.bincount(uv @ q % P, weights=flat, minlength=P).astype(np.int64)
    return i, (alpha, bank), q, h


def common_lines(counts, surface):
    counts = counts.astype(np.int64)
    assert (counts.sum((1, 2)) == 2500).all()
    sig = np.concatenate([invariant(m, surface) for m in counts])
    index = np.argsort(sig)
    ordered = sig[index]
    equal = np.flatnonzero(ordered[1:] == ordered[:-1])
    edges = [{} for _ in counts]
    bends = [set() for _ in counts]
    scales = T[1:, None] * T % P
    end = -1
    for k in equal:
        if k < end:
            continue
        end = k + 2
        while end < len(sig) and ordered[k] == ordered[end]:
            end += 1
        group = [unpack(j, counts, surface) for j in index[k:end]]
        for (i, p, u, a), (j, q, v, b) in itertools.combinations(group, 2):
            if i == j:
                continue
            roots = np.flatnonzero((a == b[scales]).all(1)) + 1
            if not len(roots):
                continue
            assert len(roots) == 1 and j not in edges[i]
            edges[i][j] = u * roots[0] % P
            edges[j][i] = v
            bends[i].add(p)
            bends[j].add(q)
    parts = set(tuple(sorted([i, *row])) for i, row in enumerate(edges))
    assert len(parts) == 7 and all(len(g) == 5 for g in parts)
    reduced = []
    seen = set()
    for pairs, plane in zip(bends, counts):
        ((a, b),) = [r for r in pairs if r[0]]
        assert all(q == b for p, q in pairs)
        seen.add(b)
        uv = coordinates(a, b, surface)
        reduced.append((uv - (plane.ravel() @ uv) * COUNT_INV) % P)
    assert len(seen) == K
    print(
        "Trial profiles",
        len(sig),
        "directions independent of first bend",
        sum((0, b) in row for row in bends for b in range(K)),
        flush=True,
    )
    return sorted(parts), edges, np.array(reduced)
