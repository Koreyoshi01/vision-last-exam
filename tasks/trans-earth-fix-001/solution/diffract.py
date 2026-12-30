"""Find the oblique lattice, undo the scan, and retain two aliases per star."""

import ctypes
import subprocess
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.optimize import least_squares

W = 2 * np.pi / 1080


def near(x):
    return (x + 540) % 1080 - 540


@lru_cache(maxsize=1)
def cpp():
    tmp = TemporaryDirectory()
    obj = Path(tmp.name) / "diffract.so"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-shared",
            "-fPIC",
            str(Path(__file__).with_name("diffract.cpp")),
            "-o",
            str(obj),
        ],
        check=True,
    )
    comb = ctypes.CDLL(str(obj)).comb
    comb.argtypes = [
        ctypes.c_int,
        np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS"),
        np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS"),
        ctypes.c_int,
        ctypes.c_double,
    ]
    comb.restype = ctypes.c_int
    return tmp, comb


def candidates(first):
    tmp, search = cpp()
    x = np.ascontiguousarray(near(first))
    found = np.empty((10000, 6), np.int32)
    for shift in range(len(x) + 1):
        xx = near(x + shift)
        if np.max(abs(xx)) < 539.99:
            break
    n = search(len(x), xx, found, len(found), 0.006)
    assert 0 <= n < len(found)
    return found[:n]


def spectrum(x, g):
    a = W * np.outer(x, g)
    return np.column_stack((np.sin(a), np.cos(a)))


def recover(train):
    x, y = train.T
    j = np.arange(len(x))
    v = np.diff(x, 2)
    ratio = v[1:-1] @ (v[2:] + v[:-2]) / (v[1:-1] @ v[1:-1])
    orders = np.arange(3, 19)
    g = np.array(list(combinations(orders, 2)))
    phi = x[None, :, None] * W * g[:, None]
    mat = np.concatenate(
        (
            np.broadcast_to(np.column_stack((np.ones(len(x)), j)), (len(g), len(x), 2)),
            np.sin(phi),
            np.cos(phi),
        ),
        axis=2,
    )
    q = np.linalg.solve(mat, np.broadcast_to(y[None, :, None], (len(g), 6, 1)))[..., 0]
    dy = q[:, 1]
    amp = np.hypot(q[:, 2:4], q[:, 4:])
    valid = (dy > 54.99) & (dy < 111.01) & (amp.min(1) > 30.99) & (amp.max(1) < 74.01)
    quality = abs(2 * np.cos(dy[:, None] * W * orders) - ratio)
    for i, k in zip(*np.where((quality < 0.00025) & valid[:, None])):
        h = orders[k]
        if h % 2 == 0 or h in g[i]:
            continue
        args = q[i]
        a = mat[i, :, :2] @ args[:2]
        f = np.column_stack([mat[i, :, :2], spectrum(a, [h])])
        u = np.linalg.lstsq(f, x, rcond=None)[0]
        if abs(f @ u - x).max() > 0.03:
            continue

        def resid(p):
            z = p[4] + p[5] * j
            sx = p[0] + p[1] * j + spectrum(z, [h]) @ p[2:4]
            sy = z + spectrum(sx, g[i]) @ p[6:]
            return np.r_[sx - x, sy - y]

        res = least_squares(
            resid, np.r_[u, args], x_scale="jac", xtol=1e-14, max_nfev=80
        )
        if abs(res.fun).max() < 0.00015 and 64.99 < np.hypot(*res.x[2:4]) < 125.01:
            yield h, g[i], res.x


def encoded(points, key):
    # First row of the inverse relay. Both heads share this integer combination.
    p, q = key
    first = points @ np.array([p, q])
    cand = candidates(first)
    if not len(cand):
        return
    for r in range(-18, 19):
        s, rem = divmod(1 + q * r, p)
        if rem or abs(s) > 18:
            continue
        second = (points @ np.array([r, s])) * 0.5
        X = near(first)
        Y = near(2 * second) / 2
        for seq in cand:
            x = X[seq]
            x = x[0] + np.r_[0, np.cumsum(near(np.diff(x)))]
            d = near(np.diff(Y[seq]) * 2) / 2
            # Each adjacent vertical increment lies in [-241,407]. The relay
            # preserves these increments only modulo 540 pixels.
            possible = [
                tuple(a for a in (v, v + 540) if -241.01 < a < 407.01) for v in d
            ]
            for steps in product(*possible):
                y = Y[seq[0]] + np.r_[0, np.cumsum(steps)]
                if not -21.01 < y[-1] - y[0] < 851.01:
                    continue
                for h, g, z in recover(np.column_stack([x, y])):
                    yf = Y - spectrum(X, g) @ z[6:]
                    # A half-period change also flips the horizontal scan term.
                    both = np.stack([yf, yf + 540], axis=1)
                    xf = X[:, None] - (spectrum(both.ravel(), [h]) @ z[2:4]).reshape(
                        -1, 2
                    )
                    ans = np.stack([xf, both], axis=2)

                    def find(k):
                        target = z[[0, 4]] + k * z[[1, 5]]
                        return np.flatnonzero(
                            np.min(np.linalg.norm(near(ans - target), axis=-1), axis=1)
                            < 0.02
                        )

                    if len(find(-1)):
                        continue
                    extra = find(6)
                    if len(extra) > 1:
                        continue
                    yield np.delete(ans, np.r_[seq[1:], extra], axis=0), r, s


def correct_pair(fields, verbose=False):
    order = np.argsort([len(g) for g in fields])
    i, j = order
    # Exhaust all primitive directions in the specified range. The
    # smaller group supplies the proposal. The other head must agree.
    rows = [(a, b) for a in range(1, 13) for b in range(-12, 13) if np.gcd(a, b) == 1]
    fits = []
    for key in rows:
        possible = list(encoded(fields[i], key))
        if not possible:
            continue
        for a, *aa in possible:
            for b, *bb in encoded(fields[j], key):
                if sorted([len(fields[i]) - len(a), len(fields[j]) - len(b)]) == [5, 6]:
                    if verbose:
                        print("plate", key, aa, bb, flush=True)
                    fits.append([a, b] if i == 0 else [b, a])
    (one,) = fits
    return one
