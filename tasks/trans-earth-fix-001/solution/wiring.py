"""Identify the fixed interferometer wiring using shared spacing information."""

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist


def sig(bases):
    a, b = np.triu_indices(240, 1)
    out = []
    for q in bases:
        for _ in range(4):
            q = np.linalg.qr(q / np.linalg.norm(q, axis=1)[:, None])[0]
        q /= np.linalg.norm(q, axis=1)[:, None]
        out.append(np.abs((q @ q.conj().T)[a, b]) * np.sqrt(q.shape[1]))
    z = np.column_stack(out)
    return a, b, z


def classes(bases):
    """Find repeated absolute separations using all 32 signal spaces."""
    a, b, z = sig(bases)
    counts = np.zeros(len(a), int)
    # find dense regions
    n2 = (z * z).sum(1)
    stride = 300
    for i in range(0, len(z), stride):
        zz = z[i : i + stride]
        d = n2[None, :] + n2[i : i + stride, None] - 2 * zz @ z.T
        counts[i : i + stride] = (d < 1.48**2).sum(1)
    groups = []
    seen = set()
    for k in np.argsort(-counts):
        if k in seen:
            continue
        if counts[k] < 14:
            break
        center = z[k]
        for _ in range(3):
            near = np.flatnonzero(np.linalg.norm(z - center, axis=1) < 1.48)
            center = z[near].mean(axis=0)
        seen.update(near)
        if len(near) >= 50:
            groups.append((a[near], b[near]))
    return groups


def directions(groups):
    """Use shared endpoints of repeated separation classes to orient links."""
    incidence = np.zeros((len(groups), 240), int)
    for h, (a, b) in enumerate(groups):
        incidence[h, a] = incidence[h, b] = 1
    for h, (a, b) in enumerate(groups):
        for k in range(len(groups)):
            sign = incidence[k, a] - incidence[k, b]
            if np.count_nonzero(sign) > 46:
                yield np.r_[a[sign > 0], b[sign < 0]], np.r_[b[sign > 0], a[sign < 0]]


def separate(z, i, j):
    """Diagonalize a shift before its length or sign is known."""
    p, q = z[i], z[j]
    left = np.linalg.pinv(p)
    residual = np.eye(len(i)) - p @ left
    values, vectors = np.linalg.eigh(residual * (q @ q.conj().T).conj())
    transform = left @ (vectors[:, 0, None] * q)
    roots, w = np.linalg.eig(transform)
    spacing = abs(roots[:, None] - roots[None, :]) / np.median(abs(roots))
    e = z @ w
    phase = e / e[:, [0]]
    phase /= np.maximum(abs(phase), 1e-14)
    return np.min(spacing + np.eye(len(w))), values[0], phase


def ordering(phase, sorted_coords):
    a, b = np.triu_indices(240, 1)
    z = phase[a] * phase[b].conj()
    tree = cKDTree(np.c_[z.real[:, :7], z.imag[:, :7]])
    matches = tree.query_ball_point(tree.data, 0.02, return_length=True)
    reverse = cKDTree(np.c_[z.real[:, :7], -z.imag[:, :7]])
    opp = reverse.query_ball_point(tree.data, 0.02, return_length=True)
    # Compare histograms of difference multiplicities on the complete graph.
    p = np.zeros((240, 240), int)
    p[a, b] = matches + opp
    p += p.T
    d = abs(sorted_coords[:, None] - sorted_coords)
    t = np.bincount(d.ravel())[d] // 2
    np.fill_diagonal(t, 0)
    cost = cdist(np.sort(p), np.sort(t), metric="cityblock")
    chosen = cost.argmin(1)
    if not (np.all((cost == 0).sum(axis=1) == 1) and len(np.unique(chosen)) == 240):
        return None
    estimates = sorted_coords[chosen]
    assert np.array_equal(p, t[chosen][:, chosen])
    # Check the full relative phase data, including the components not
    # used to build the candidate signatures. Equal physical differences
    # must produce equal phase ratios for every column.
    i, j = np.where(estimates[:, None] > estimates)
    dif = estimates[i] - estimates[j]
    order = np.argsort(dif)
    same = np.diff(dif[order]) == 0
    ratios = phase[i] * phase[j].conj()
    worst = np.max(np.abs(np.diff(ratios[order], axis=0)[same]))
    if worst > 0.04:
        return None
    return estimates, worst


def identify(bases, coordinates):
    groups = classes(bases)
    candidates = []
    for i, j in directions(groups):
        for space in sorted(bases, key=lambda a: a.shape[1])[:18]:
            sep, val, ph = separate(space, i, j)
            if sep > 0.001 and val < 1e-6:
                candidates.append((max(val, 0) / sep**2, ph))
    verified = []
    for _, ph in sorted(candidates, key=lambda v: v[0]):
        result = ordering(ph, coordinates)
        if result is None:
            continue
        grid, worst = result
        print(
            "Wiring classes",
            [len(a) for a, b in groups],
            "peak ratio difference",
            worst,
            flush=True,
        )
        verified.append(grid)
        if len(verified) == 2:
            assert np.array_equal(*verified)
            return verified[0]
    raise ValueError("No consistent ordering of the array")
