"""Recover phase images from blind three-copy intensity measurements."""

import cv2
import numpy as np

N = 71
K = 16
R, C = np.indices((N, N))
TURN = 2j * np.pi / N


def load(folder):
    arrays = [cv2.imread(str(p), -1) for p in sorted(folder.glob("camera_*.png"))]
    data = np.stack(arrays)
    assert data.shape == (19, 8 * N, K * N) and data.dtype == np.uint16
    u = data.reshape(-1, N, K, N).transpose(0, 1, 3, 2).astype(float)
    return np.sinh((u - 32768) / 7120) / 1.45


def register(y):
    # Find a block diagonal change of basis between the local image spaces.
    l = y.shape[0]
    a = y.reshape(l, -1, K).transpose(1, 0, 2).copy()
    a -= a.mean(1, keepdims=True)
    val, vec = np.linalg.eigh(a.transpose(0, 2, 1) @ a)
    print("basis gaps", val[:, 6].max(), val[:, 7].min())
    assert val[:, 6].max() < 1e-3 * val[:, 7].min()
    ref = val[:, 7].argmax()
    u = vec[:, :, 7:]
    v = vec[ref, :, :7]
    # A map H from the local data onto the reference space obeys U^T H V=0.
    i = np.repeat(np.arange(K), 2)
    j = i // 2 * 2 + np.arange(32) % 2
    p = u @ u.transpose(0, 2, 1)
    q = v @ v.T
    gram = p[:, i[:, None], i] * q[j[:, None], j]
    e, g = np.linalg.eigh(gram)
    print("alignment gaps", e[:, 0].max(), e[:, 1].min())
    assert e[:, 0].max() < 1e-3 * e[:, 1].min()
    h = g[:, :, 0].reshape(-1, K // 2, 2, 2)
    h *= np.sign(np.trace(h, axis1=-1, axis2=-2).sum(1))[:, None, None, None]
    z = a.reshape(-1, l, K // 2, 2)
    w = np.einsum("ltka,lkab->ltkb", z, h).reshape(-1, l, K)
    return (w @ u[ref]).transpose(1, 0, 2).reshape(l, N, N, 9)


def copies(frames):
    a = register(frames).reshape(-1, 9)
    val, basis = np.linalg.eigh(a.T @ a / len(a))
    x = (a @ (basis / np.sqrt(val))).reshape(*frames.shape[:3], 9)
    from carriers import recover_axes
    from raster import register_grid
    from stabilize import steady

    still = steady(x)
    return recover_axes(register_grid(x, still), still)


def center(x):
    # Recover the AC-coupled offsets using the quadratic identities.
    n, l = N * N, len(x)
    a = x.transpose(1, 2, 0, 3).reshape(n, l, 9)
    t = np.concatenate([a, np.ones((n, l, 1))], axis=2)
    pinv = np.linalg.pinv(t)
    i, j = np.triu_indices(9)
    basis = np.zeros((45, 9, 9))
    basis[np.arange(45), i, j] = basis[np.arange(45), j, i] = np.where(
        i == j, 1, 1 / np.sqrt(2)
    )
    gram = np.zeros((45, 45))
    linear = []
    for start in range(0, n, 128):
        part = slice(start, start + 128)
        y = a[part]
        u = y[:, :, i] * y[:, :, j] * np.where(i == j, 1, np.sqrt(2))
        beta = pinv[part] @ u
        residual = (u - t[part] @ beta).reshape(-1, 45)
        gram += residual.T @ residual
        linear.extend(beta[:, :9])
    val, vec = np.linalg.eigh(gram)
    print("center gaps", val[8:10])
    assert val[8] < 1e-4 * val[9]
    q = np.einsum("ki,ijl->kjl", vec[:, :9].T, basis)
    b = (np.array(linear) @ vec[:, :9]).swapaxes(-2, -1).reshape(n, -1)
    center = -0.5 * b @ np.linalg.pinv(q.reshape(-1, 9)).T
    return x + center.reshape(N, N, 9)


def quadrics(b):
    # Nine vanishing quadratic forms among the nine Hermitian coordinates.
    z = b.reshape(-1, 9)
    i, j = np.triu_indices(9)
    basis = np.zeros((45, 9, 9))
    basis[np.arange(45), i, j] = basis[np.arange(45), j, i] = np.where(
        i == j, 1, 1 / np.sqrt(2)
    )
    g = np.zeros((45, 45))
    for a in np.array_split(z, 32):
        v = (a[:, i] * a[:, j]).T * np.where(i == j, 1, np.sqrt(2))[:, None]
        v /= np.maximum(1.0, np.sum(a * a, axis=1))
        g += v @ v.T
    vals, vec = np.linalg.eigh(g)
    print("quadratic gap", vals[8:10])
    assert vals[8] < 1e-4 * vals[9]
    forms = np.einsum("ki,ijl->kjl", vec.T, basis)
    return forms[:9], forms[9:]


def cross(x, d):
    # Tangent actions preserving the rank-one cone and its diagonals.
    q, u = quadrics(x)
    tangents = np.einsum("qij,vjk->qvik", q, u).reshape(-1, 81)
    constraints = np.einsum("ji,kl->jkil", d, np.eye(9)).reshape(-1, 81)
    _, s, v = np.linalg.svd(np.vstack([tangents, constraints]), full_matrices=False)
    print("tangent gap", s[-4:])
    assert s[-2] < 1e-3 * s[-3]

    def choice(angle):
        t = (v[-1] * np.cos(angle) + v[-2] * np.sin(angle)).reshape(9, 9)
        eig, vec = np.linalg.eig(t.T)
        ids = np.argsort(eig.imag)[-3:]
        return np.diff(np.r_[0, eig[ids].imag]).min(), vec[:, ids]

    _, basis = max((choice(a) for a in np.arange(0.0, 3.14, 0.12)), key=lambda v: v[0])
    a = x.reshape(-1, 9)
    products = a @ basis
    diags = a @ d.T
    power = abs(products) ** 2
    targets = diags[:, [0, 0, 1]] * diags[:, [1, 2, 2]]

    def size(a):
        return np.linalg.norm(a, axis=0)

    similarity = (power / size(power)).T @ (targets / size(targets))
    print("mode correlations", similarity)
    order = similarity.argmax(axis=0)
    assert len(set(order)) == 3 and similarity.max(0).min() > 0.99
    products = products[:, order] * np.sqrt(size(targets) / size(power)[order])
    a, b, c = products.T

    # Pick orientations by triangle consistency. A simultaneous conjugation remains.
    def closure(b, c):
        g = (a * c * b.conj()).mean()
        return abs(g), b, c * abs(g) / g

    _, b, c = max(
        (closure(v, w) for v in (b, b.conj()) for w in (c, c.conj())),
        key=lambda x: x[0],
    )
    shape = x.shape[:3]
    z = np.stack([a, b, c], axis=-1).reshape(*shape, 3)
    print("triangle discrepancy", np.max(abs(a * c - b * diags[:, 1])))
    return diags.reshape(*shape, 3), z


def align(data, move):
    loc = R[:, :, None] * move[0] + C[:, :, None] * move[1]
    y, x = (loc % N).transpose(2, 0, 1)
    return data[:, y, x]


def unit(a):
    return a / np.maximum(abs(a), 1e-16)


def relphase(z):
    a, b, c = [z[..., i] for i in range(3)]
    flux = (
        a * np.roll(b, -1, axis=1) * np.roll(a, -1, axis=2).conj() * b.conj()
    ).mean()
    k = int(np.rint(N * np.angle(flux) / (2 * np.pi)))
    print("flux", k, flux)
    assert abs(np.angle(flux * np.exp(-TURN * k))) < 0.01
    ramp = np.exp(-TURN * k * R)
    b = b * ramp
    c = c * ramp

    def holonomy(u, axis):
        w = unit(u).prod(axis=axis).mean()
        print("cycle", w)
        assert abs(w) > 0.9
        return np.exp(1j * np.angle(w) / N)

    p = holonomy(a, 1)
    q = holonomy(b, 2)
    return [a / p, b / q, c * p / q]


def sync(terms):
    import scipy.sparse as sp
    from scipy.sparse.linalg import spsolve

    n = N * N
    src = np.arange(n).reshape(N, N)
    ii = np.tile(src.ravel(), len(terms))
    jj = np.concatenate(
        [np.roll(src, (-i, -j), axis=(0, 1)).ravel() for _, (i, j) in terms]
    )
    z = np.concatenate([val.ravel() for val, _ in terms])
    ind = np.arange(n)
    main = np.bincount(ii, abs(z), minlength=n) + np.bincount(jj, abs(z), minlength=n)
    pin = np.argmax(main)
    main[pin] += 1.0
    mat = sp.csc_matrix(
        (np.r_[main, -z, -z.conj()], (np.r_[ind, jj, ii], np.r_[ind, ii, jj])),
        shape=(n, n),
    )
    u = spsolve(mat, (ind == pin).astype(complex))
    return unit(u).reshape(N, N)


def field(frames):
    x, d, move = copies(frames)
    d /= (d @ x.mean(axis=(0, 1, 2)))[:, None]
    diags, links = cross(x, d)
    g = align(diags, move)
    mag = np.sqrt(
        np.maximum(
            0,
            (g[..., 0] + np.roll(g[..., 1], 1, axis=1) + np.roll(g[..., 2], 1, axis=2))
            / 3,
        )
    )
    a, b, c = relphase(align(links, move))
    vals = np.array(
        [
            sync([(u, (1, 0)), (v, (0, 1)), (np.roll(w, 1, axis=0), (-1, 1))])
            for u, v, w in zip(a, b, c)
        ]
    )
    loc = R[:, :, None] * move[0] + C[:, :, None] * move[1]
    y, x = (loc % N).transpose(2, 0, 1)
    out = np.empty_like(vals)
    out[:, y, x] = vals * mag
    return out


def unbias(f):
    # Recover the physical optical basis using the two calibration gratings.
    spec = np.fft.fft2(abs(f[:3]) ** 2)
    c = np.fft.ifft2(spec[1:] * spec[:1].conj()).real
    axes = np.array(np.unravel_index(c.reshape(2, -1).argmax(1), (71, 71))).T
    print("optical directions", axes)
    assert round(np.linalg.det(axes)) % N
    idx = R[:, :, None] * axes[0] + C[:, :, None] * axes[1]
    f = f[:, idx[..., 0] % 71, idx[..., 1] % 71]
    edges = []
    for r, (i, j) in enumerate([(1, 0), (0, 1)], 1):
        e = np.roll(f[r], (-i, -j), axis=(0, 1)) * f[0].conj()
        cycle = unit(e).prod(axis=r - 1).mean()
        print("pupil cycle", cycle)
        e *= np.exp(-1j * np.angle(cycle) / N)
        edges.append((e, (i, j)))
    pupil = sync(edges)
    x = np.fft.ifft2(f / pupil, norm="ortho")
    print("flat probe spatial spread", np.std(abs(x[0])))
    z = x * unit(x[0].conj())
    z[:4] = unit(z[:4])
    code = np.exp(TURN * (7 * R * R + 3 * R * C + 11 * C * C))

    def score(c):
        prod = np.fft.fft2(z[3]) * np.fft.fft2(c).conj()
        v = abs(np.fft.ifft2(prod)) / N**2
        pos = np.unravel_index(v.argmax(), v.shape)
        return v[pos], pos

    p = score(code)
    m = score(code.conj())
    print("sense", p, m)
    assert max(p[0], m[0]) > 0.99 and min(p[0], m[0]) < 0.1
    direct = p[0] > m[0]
    shift = p[1] if direct else m[1]
    z = np.roll(z, (-shift[0], -shift[1]), axis=(1, 2))
    if not direct:
        z = z[:, (-R) % N, (-C) % N].conj()
    border = (R < 2) | (C < 2) | (R > N - 3) | (C > N - 3)
    return z * unit(z[:, border].mean(axis=1)).conj()[:, None, None]


def recover(folder):
    frames = load(folder)
    from taps import remove

    f = field(remove(frames))
    ratios = unbias(f)[:, 2:-2, 2:-2]
    from contact import restore
    from fibres import untaper

    decoded = untaper(ratios[4:])
    from phase_lift import lift

    return restore(lift(decoded))
