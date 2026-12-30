"""Recover camera settings and temporal order from the integer images."""

import ctypes
import itertools
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from curvature import common_lines

P = 67
D = np.array([[1, -3], [-2, -4], [3, 1], [-3, 2], [2, 5]])
INV = np.array([0] + [pow(i, -1, P) for i in range(1, P)])
XY = np.indices((P, P))[::-1].reshape(2, -1)


def inverse2(m):
    a, b, c, d = m.ravel()
    det = (a * d - b * c) % P
    assert det
    return INV[det] * np.array([[d, -b], [-c, a]]) % P


def multiple(x, y):
    j = 0 if y[0] else 1
    t = x[j] * INV[y[j]] % P
    return t if np.array_equal(x, t * y % P) else 0


def fit(images, edges):
    h = []
    scale = np.zeros((5, 5), dtype=np.int64)
    for a, i in enumerate(images):
        js = [b for b in range(5) if b != a]
        w = np.array([edges[i][images[b]] for b in js])
        v = (D[js] - D[a]) @ np.array([[0, -1], [1, 0]]) % P
        v[:a] = (-v[:a]) % P
        vi = inverse2(v[:2])
        wi = inverse2(w[:2])
        # Normalize so the third direction maps exactly.
        coeff = (w[2] @ wi) * INV[v[2] @ vi % P] % P
        f = vi @ (coeff[:, None] * w[:2]) % P
        last = multiple(v[3] @ f % P, w[3])
        if not last:
            return
        h.append(f)
        scale[a, js] = [*coeff, 1, last]
    mult = scale[0] * INV[scale[:, 0]] % P
    mult[0] = 1
    sk = scale * mult[:, None] % P
    if np.array_equal(sk, sk.T):
        return np.array(h) * mult[:, None, None] % P


def sectors(counts, surface):
    groups, edges, coords = common_lines(counts, surface)
    print("Shared line profiles", sum(map(len, edges)) // 2, flush=True)
    aligned = []
    references = []
    for g in groups:
        choices = []
        for order in itertools.permutations(g):
            h = fit(order, edges)
            if h is not None:
                choices.append((list(order), h))
        print("Grating and mount assignments", len(choices), flush=True)
        ((order, h),) = choices
        rows = coords[order] @ h.transpose(0, 2, 1) % P
        image = np.empty((5, P * P), np.int64)
        np.put_along_axis(
            image,
            rows[:, :, 0] + P * rows[:, :, 1],
            counts[order].reshape(5, -1),
            axis=1,
        )
        aligned.append(image)
        references.append(inverse2(h[0])[0, 0])
    return np.array(aligned), np.array(references)


def poly_coeff(v, d):
    mat = v[: d + 1, None] ** np.arange(d + 1) % P
    M = np.column_stack([mat, np.eye(len(mat), dtype=np.int64)])
    for i in range(len(M)):
        k = i + np.flatnonzero(M[i:, i])[0]
        M[[k, i]] = M[[i, k]]
        M[i] = M[i] * INV[M[i, i]] % P
        r = M[:, i].copy()
        r[i] = 0
        M = (M - r[:, None] * M[i]) % P
    return M[:, d + 1 :]


def conditions(ticks, degree):
    test = ticks[degree + 1 :, None] ** np.arange(degree + 1) % P
    return np.column_stack(
        [(-test @ poly_coeff(ticks, degree)) % P, np.eye(len(test), dtype=np.int64)]
    )


def moments(maps):
    # Across five simultaneous projections the degree-d moment is a
    # polynomial of degree d in the known displacement, for d up to 4.
    pure = {}
    mixed = {}
    for j, (axis, d) in enumerate(zip(XY, D.T)):
        for k in (2, 3, 4):
            obs = maps @ (axis**k) % P
            m = obs[:, : k + 1] @ poly_coeff(d, k).T % P
            assert np.array_equal(m @ (d[:, None] ** np.arange(k + 1)).T % P, obs)
            if j:
                assert np.array_equal(pure[k], m[:, k])
            pure[k] = m[:, k]
            mixed[j, k - 1] = m[:, k - 1] * INV[k] % P
    return pure, mixed


def temporal(pure, ref):
    assert pure[2].all()
    data = np.array([pure[2], pure[3], pure[4], ref], dtype=np.int32)
    with TemporaryDirectory() as temp:
        src = Path(__file__).with_name("shutter.cpp")
        lib = Path(temp) / "shutter.so"
        subprocess.run(
            ["c++", "-std=c++17", "-O3", "-shared", "-fPIC", str(src), "-o", str(lib)],
            check=True,
        )
        f = ctypes.CDLL(str(lib)).shutters
        array = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
        f.argtypes = [array, array, ctypes.c_int]
        f.restype = ctypes.c_int
        out = np.empty((50000, 7, 3), dtype=np.int32)
        n = f(data, out, len(out))
    assert 0 < n <= len(out)
    print("Schedules consistent with spectral moments", n, flush=True)
    return out[:n].astype(np.int64).transpose(0, 2, 1)


def drift(ticks, perm, g, pure, mixed):
    # The scale law and two pinned chromatic offsets leave twelve unknowns.
    free = np.flatnonzero((ticks != -1) & (ticks != 0))
    F = np.column_stack([ticks, ticks**2])
    rows = []
    for j in range(2):
        for k in (1, 2, 3):
            a = mixed[j, k][perm] * g ** (k + 1) % P
            b = pure[k + 1][perm] * g ** (k + 1) % P
            cond = conditions(ticks, k + 2)
            block = np.zeros((len(cond), 13), np.int64)
            block[:, :2] = (cond * a) @ F
            block[:, 2 + 5 * j : 7 + 5 * j] = -(cond * b)[:, free]
            block[:, 12] = -cond @ a
            rows.extend(block)
    M = np.array(rows) % P
    rank = 0
    for i in range(12):
        nz = np.flatnonzero(M[rank:, i])
        if not len(nz):
            continue
        j = rank + nz[0]
        M[[rank, j]] = M[[j, rank]]
        M[rank] = M[rank] * INV[M[rank, i]] % P
        col = M[:, i].copy()
        col[rank] = 0
        M = (M - col[:, None] * M[rank]) % P
        rank += 1
    if M[rank:, 12].any():
        return
    assert rank == 12
    sol = M[:, 12]
    gain = (1 + F @ sol[:2]) % P
    if not gain.all():
        return
    walk = np.zeros((7, 2), dtype=int)
    walk[free] = sol[2:].reshape(2, 5).T
    return gain, walk


def times(maps, ref):
    pure, mixed = moments(maps)
    squares = np.stack(
        [maps[:, 0] @ (v * w) % P for v, w in (XY[[0, 0]], XY[[0, 1]], XY[[1, 1]])]
    )
    ways = []
    for ticks, perm, g in temporal(pure, ref):
        optics = drift(ticks, perm, g, pure, mixed)
        if optics is None:
            continue
        gain, walk = optics
        disp = (gain[:, None, None] * D + walk[:, None]) % P
        # Remove the spectral shift from second moments of grating 0.
        z = pure[2][perm] * g**2 % P
        xz = (
            np.stack(
                [mixed[j, 1][perm] * g**2 * gain - walk[:, j] * z for j in range(2)]
            )
            % P
        )
        u, v = disp[:, 0].T
        xx, xy, yy = squares[:, perm] * (g * gain) ** 2 % P
        xx -= 2 * u * xz[0] + u * u * z
        xy -= u * xz[1] + v * xz[0] + u * v * z
        yy -= 2 * v * xz[1] + v * v * z
        if (conditions(ticks, 4) @ np.stack([xx, xy, yy], 1) % P).any():
            continue
        ways.append((ticks, perm, g, gain, disp))
    print("Calibrations after spatial moments", len(ways), flush=True)
    ((ticks, perm, g, gain, disp),) = ways
    print("Recovered times", ticks, "pitch factors", gain, flush=True)
    target = np.empty_like(maps)
    for i, (src, b) in enumerate(zip(perm, g * gain)):
        x, y = b * XY % P
        target[i][:, x + P * y] = maps[src]
    return target, disp, ticks


def register(counts, surface):
    return times(*sectors(counts, surface))
