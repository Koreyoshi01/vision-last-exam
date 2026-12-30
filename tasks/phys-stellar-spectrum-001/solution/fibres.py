"""Blind fibre grouping, complex unmixing and two-dimensional position recovery."""

import numpy as np


def batch(b):
    # The four latent sums of six normalized output powers are separately constant.
    m = len(b)
    bay = b.reshape(m, 187, 24).transpose(1, 0, 2)
    powers = abs(bay) ** 2
    powers -= powers.mean(1, keepdims=True)
    vals, v = np.linalg.eigh(powers.transpose(0, 2, 1) @ powers)
    print("fibre energies", vals[:, 3].max(), vals[:, 4].min())
    p = v[:, :, :4]
    p /= np.linalg.norm(p, axis=2, keepdims=True)
    sim = p @ p.swapaxes(-2, -1)
    same = sim > 0.95
    assert np.all(same.sum(2) == 6)
    first = same.argmax(2) == np.arange(24)
    assert np.all(first.sum(1) == 4)
    ii, jj = np.where(same[first])
    groups = jj.reshape(187, 24)
    arr = bay[np.arange(187)[:, None], :, groups].reshape(748, 6, m).transpose(0, 2, 1)
    powers = abs(arr) ** 2
    d = powers - powers.mean(1, keepdims=True)
    w = np.linalg.eigh(d.transpose(0, 2, 1) @ d)[1][:, :, 0]
    scale = np.sqrt(6 * w / (w * powers.mean(1)).sum(1, keepdims=True))
    return arr * scale[:, None, :]


def unmix(z):
    # For unit-modulus inputs, the 6-D nullspace consists of matrices
    # diagonal in the source basis. Find a separating Hermitian member.
    b, m, n = z.shape
    f = (z[:, :, :, None].conj() * z[:, :, None, :]).reshape(b, m, n * n)
    f -= f.mean(1, keepdims=True)
    vals, v = np.linalg.eigh(f.conj().transpose(0, 2, 1) @ f)
    print("unit magnitude basis", vals[:, n - 1].max(), vals[:, n].min())
    p = v[:, :, :n]
    rng = np.random.default_rng(821)
    h = rng.normal(size=(n * n, 36)) + 1j * rng.normal(size=(n * n, 36))
    g = (p @ (p.transpose(0, 2, 1).conj() @ h)).transpose(0, 2, 1).reshape(b, -1, n, n)
    g = g + g.conj().swapaxes(-2, -1)
    eig, basis = np.linalg.eigh(g)
    dist = np.diff(eig, axis=2).min(2)
    i = dist.argmax(1)
    demix = basis[np.arange(b), i].conj()
    # Iterate projections to Hermitian forms diagonal in the source basis.
    for _ in range(8):
        forms = demix.conj()[:, :, None, :] * demix[:, None, :, :]
        forms = forms.reshape(b, n * n, n)
        g = (
            (p @ (p.conj().swapaxes(1, 2) @ forms))
            .transpose(0, 2, 1)
            .reshape(b, n, n, n)
        )
        _, Q = np.linalg.eigh(g + g.conj().swapaxes(2, 3))
        best = Q[:, :, :, -1].swapaxes(1, 2).conj()
        a, _, v = np.linalg.svd(best)
        demix = a @ v
    from unwind import separate

    z, demix = separate(z, demix)
    # Refine on the unit-circle equations with phase fixed by the flat test.
    for _ in range(2):
        u = z @ demix
        jac = z[:, :, None, :] * u.conj()[:, :, :, None]
        jac = np.concatenate([jac.real, -jac.imag], axis=-1).transpose(0, 2, 1, 3)
        rhs = ((1 - abs(u) ** 2) / 2).transpose(0, 2, 1)
        gram = jac.swapaxes(-2, -1) @ jac
        update = np.linalg.solve(
            gram + 1e-6 * np.eye(2 * n), jac.swapaxes(-2, -1) @ rhs[:, :, :, None]
        )[..., 0]
        demix += (update[:, :, :n] + 1j * update[:, :, n:]).transpose(0, 2, 1)
    x = z @ demix
    print("unit amplitude", abs(abs(x) - 1).max())
    return x.transpose(1, 0, 2).reshape(m, -1)


def indices(a):
    n = 67
    # Multiples of the full angular order distinguish all 67 fringe lines.
    phases = a[1:3] ** n
    curve = np.concatenate([phases.real, phases.imag], axis=0).T
    used = np.zeros(n * n, bool)
    out = []
    for _ in range(n):
        first = np.flatnonzero(~used)[0]
        c = curve[first]
        for _ in range(3):
            ds = ((curve - c) ** 2).sum(1) + used * 50
            group = np.argpartition(ds, n)[:n]
            c = curve[group].mean(0)
        used[group] = True
        out.append(group)
    out = np.stack(out)
    assert used.all()
    loc = phases[:, out]
    c = loc.mean(2, keepdims=True)
    print("line registration scatter", abs(c - loc).max())
    offset = np.angle(c) / (2 * np.pi)
    val = np.angle(a[1:3, out]) * n / (2 * np.pi) - offset
    print("nearest order residual", abs(val - val.round()).max())
    p, q = val.round().astype(int)
    # Find the unique linear combination of the two chirps of degree one.
    ids = (p - np.arange(n)[:, None, None] * q) % n
    feasible = (np.diff(np.sort(ids, axis=-1)) == 1).all(axis=(1, 2))
    (choice,) = np.flatnonzero(feasible)
    scans = np.take_along_axis(out, ids[choice].argsort(axis=-1), axis=1)
    phase = np.angle(a[3, scans])
    spec = np.fft.fft(phase, axis=-1) / n
    i, j = abs(spec[:, :34]).mean(0).argsort()[::-1][:2]
    print("line harmonics", i, j)
    r0 = np.arange(n)[None, :]

    def trial(i, j):
        u = np.rint(np.angle(1j * spec[:, i]) * n / (2 * np.pi)).astype(int)
        v = np.rint(np.angle(spec[:, j]) * n / (2 * np.pi)).astype(int)
        y = (u[:, None] + i * r0) % n
        x = (v[:, None] + j * r0) % n
        w = 2 * np.pi / n
        h = (
            0.86 * np.sin(w * y)
            + 0.50 * np.cos(w * x)
            + 0.29 * np.sin(w * (y + x))
            + 0.14 * np.sin(w * (2 * y - x))
        )
        return abs(phase - h).max(), y * n + x

    scores = sorted(
        [trial(s * i, t * j) for s in [1, -1] for t in [1, -1]], key=lambda x: x[0]
    )
    print("coordinate alternatives", [q[0] for q in scores])
    assert scores[0][0] < 0.01 < scores[1][0]
    locations = scores[0][1]
    assert np.unique(locations).size == n * n
    order = scans.ravel()[locations.ravel().argsort()]
    # Average the four probes to improve the constant phase reference.
    corr = np.zeros(n * n)
    corr[out] = (val - np.rint(val)).sum(0) * 2 * np.pi / n
    y, x = np.indices((n, n)).reshape(2, -1)
    w = 2 * np.pi / n
    tag = (
        0.86 * np.sin(w * y)
        + 0.50 * np.cos(w * x)
        + 0.29 * np.sin(w * (y + x))
        + 0.14 * np.sin(w * (2 * y - x))
    )
    corr[order] += np.angle(a[3, order]) - tag
    return order, corr[order] / 4


def untaper(z):
    flat = z.reshape(len(z), -1)
    content = unmix(batch(flat[:, :-1]))
    z = np.column_stack([content, flat[:, -1]])
    z = np.exp(1j * np.angle(z * z[:1].conj()))
    order, corr = indices(z)
    return (z[4:, order] * np.exp(-1j * corr)).reshape(-1, 67, 67)
