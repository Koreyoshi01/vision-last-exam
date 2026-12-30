"""Blind alignment of the two tritters and their angular carriers."""

import numpy as np

N = 71
Y, X = np.indices((N, N))
TURN = 2j * np.pi / N
r = np.stack([Y, X], axis=-1)


def identify(x):
    # Find six displacements without a spatially fixed power axis.
    co = np.zeros((N, N, 9, 9), complex)
    for frame in x:
        spec = np.fft.fft2(frame, axes=(0, 1))
        co += spec[:, :, :, None].conj() * spec[:, :, None, :]
    corr = np.fft.ifft2(co, axes=(0, 1)).real / np.prod(x.shape[:3])
    s = np.linalg.svd(corr, compute_uv=False)
    scores = s[..., 0]
    print("lags", np.sort(scores.ravel())[-12:])
    ids = np.unravel_index(np.argsort(scores.ravel())[-7:-1], (N, N))
    return -np.array(ids).T


def shared(x, dirs):
    # Every translated pair shares a local time trace.
    z = x.transpose(1, 2, 0, 3)
    q, u = np.linalg.qr(z, mode="reduced")
    left = []
    gaps = []
    for dx, dy in dirs:
        adjacent = np.roll(q, (dx, dy), axis=(0, 1))
        inner = adjacent.swapaxes(-2, -1) @ q
        val, vec = np.linalg.eigh(inner.swapaxes(-2, -1) @ inner)
        gaps.append([val[:, :, -2].max(), val[:, :, -1].min()])
        left.append(vec[:, :, :, -1])
    print("shared subspaces", gaps)
    left = np.stack(left, axis=-2)
    same = abs(left @ left.swapaxes(-2, -1)).mean(axis=(0, 1))
    print("same copy", same)
    rows = np.flatnonzero(same[0] > 0.98)
    assert len(rows) == 2
    move = dirs[rows]
    idx = [0] + [np.where(((dirs + d) % N == 0).all(1))[0][0] for d in move]
    assert round(np.linalg.det(move)) % N != 0
    print("shifts", move)
    axes = []
    for i in idx:
        test = np.where(same[i] > 0.98)[0]
        assert len(test) == 2
        a, b = [left[:, :, t] for t in test]
        b = b * np.sign((a * b).sum(axis=-1))[..., None]
        axes.append(a + b)
    ax = np.linalg.solve(u, np.stack(axes, axis=-1))
    # At all sites the sum of the three powers is preserved. Find common trace.
    q, u = np.linalg.qr(ax, mode="reduced")
    val, v = np.linalg.eigh((q @ q.swapaxes(-2, -1)).mean(axis=(0, 1)))
    print("Trace eigenvalues", val)
    m = (q.swapaxes(-2, -1) @ v[:, -1])[..., None]
    scales = np.linalg.solve(u, m)[..., 0]
    ax *= scales[..., None, :]
    return ax, move


def scale(x, ax, move):
    power = np.linalg.norm(x.transpose(1, 2, 0, 3) @ ax, axis=-2)
    rhs = np.zeros((N, N))
    denom = 0.0
    for j, (v, u) in enumerate(move, 1):
        z = np.log(power[..., 0] / np.roll(power[..., j], (v, u), axis=(0, 1)))
        phase = 1 - np.exp(-TURN * (r @ np.array([v, u])))
        rhs = rhs + phase.conj() * np.fft.fft2(z)
        denom = denom + abs(phase) ** 2
    denom[0, 0] = 1
    factor = np.exp(np.fft.ifft2(rhs / denom).real)
    print("Scale bounds", factor.min(), factor.max())
    return factor


def remap(x, ax, two):
    # The outer carrier partitions the 49 observed frequencies into translates.
    fs = np.fft.fft2(ax, axes=(0, 1)) / N**2
    energy = np.linalg.norm(fs, axis=(2, 3))
    k = 49 if two else 7
    indices = np.unravel_index(np.argsort(energy.ravel())[-k:], (N, N))
    print("spectral gap", np.sort(energy.ravel())[-k - 2 : -k + 3])
    bins = np.array(indices).T
    vals = fs[indices]
    u, s, v = np.linalg.svd(vals, full_matrices=False)
    corr = abs(u[:, :, 0].conj() @ u[:, :, 0].T)
    if two:
        adj = corr > 0.99
        print("inner hits", np.unique(adj.sum(1), return_counts=True))
        groups = list({tuple(np.flatnonzero(row)) for row in adj if row.sum() == 7})
        groups = [list(g) for g in groups]
        middle = sorted(set(range(k)) - set(sum(groups, [])))
    else:
        groups = [[i] for i in range(k) if bins[i].any()]
        middle = [i for i in range(k) if not bins[i].any()]
    assert len(groups) == 6 and len(middle) == (7 if two else 1)

    def vectors(group):
        w = vals[group].transpose(1, 0, 2).reshape(9, -1)
        return np.linalg.svd(w, full_matrices=False)[0]

    basis = vectors(middle)[:, :3]
    terms = []
    inners = set(map(tuple, bins[middle]))
    for g in groups:
        roots = [
            shift
            for shift in bins[g]
            if set(map(tuple, (bins[g] - shift) % N)) == inners
        ]
        (f,) = roots
        terms.append(f)
        basis = np.column_stack([basis, vectors(g)[:, 0]])
    print("carriers", terms, "basis condition", np.linalg.cond(basis))
    w = np.vstack([np.zeros((3, 2)), terms])
    phase = np.exp(TURN * (r @ w.T))
    inv = np.linalg.inv(basis)
    matrix = (basis * phase[..., None, :]) @ inv
    print("residual imaginary", abs(matrix.imag).max())
    x = x.transpose(1, 2, 0, 3) @ matrix.real
    shifted = np.linalg.solve(matrix.real, ax)
    return x.transpose(2, 0, 1, 3), shifted


def recover_axes(x, still):
    from readout import center
    from stabilize import undo

    anchor = x[still]
    anchor -= anchor.mean(0)
    dirs = identify(anchor)
    ax, move = shared(anchor, dirs)
    factors = scale(anchor, ax, move)
    x = center(x / factors[None, :, :, None])
    x = undo(x, still, ax, move)
    for two in (True, False):
        x, ax = remap(x, ax, two)
    print("residual power location dependence", ax.std(axis=(0, 1)).max())
    return x, ax.mean(axis=(0, 1)).T, move
