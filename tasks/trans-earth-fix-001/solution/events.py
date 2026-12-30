"""Recover calibrated sky point sets from a sparse crossed-arm interferometer."""

import json
from functools import lru_cache

import cv2
import numpy as np
from demix import demix
from scipy.optimize import minimize
from wiring import identify

N = 1080


def complete(d, cal=False):
    keep = d != 0
    x, s, _v = np.linalg.svd(d, full_matrices=False)
    r = 18 if cal else 7 + (s[6:39] / s[7:40]).argmax()
    q = x[:, :r]
    b = d.copy()
    last = 1.0
    for it in range(80):
        # Project to the leading rank-r row space, then the column space.
        z = b.T @ q.conj()
        z = np.linalg.qr(z, mode="reduced")[0]
        a = b @ z.conj()
        q = np.linalg.qr(a, mode="reduced")[0]
        f = a @ z.T
        delta = (d - f) * keep
        e = np.mean(abs(delta) ** 2) ** 0.5
        if e < 0.00045 or (it > 8 and e > last * 0.99999):
            break
        b = f + 1.45 * delta
        last = e
    assert e < 0.001
    return f


def near(t):
    return (t + N / 2) % N - N / 2


def pairs(grid, d):
    _vals, i, j = np.intersect1d(grid, grid - d, return_indices=True)
    return i, j


def basis(z, grid, d):
    # For two translated subarrays, the signal subspaces are diagonally
    # equivalent. Find the relative gain vector by orthogonal projection.
    i, j = pairs(grid, d)
    p, q = z[i], z[j]
    left = np.linalg.pinv(p)
    residual = np.eye(len(i)) - p @ left
    _values, vectors = np.linalg.eigh(residual * (q @ q.conj().T).conj())
    transform = left @ (vectors[:, 0, None] * q)
    roots, w = np.linalg.eig(transform)
    spacing = abs(roots[:, None] - roots[None, :]) / np.median(abs(roots))
    return np.min(spacing + np.eye(len(w))), w


def poles(z, grid):
    # Column ratios cancel all receiver gains. Lags of increasing length
    # resolve the phase ambiguity before fitting over the whole aperture.
    h = z * np.conj(z[:, [0]])
    h /= np.maximum(abs(h), 1e-12)
    x = np.zeros(z.shape[1])
    for d in [1, 37, 613]:
        i, j = pairs(grid, d)
        phase = np.angle(np.mean(h[j] * np.conj(h[i]), axis=0)) * N / (2 * np.pi)
        x += near(phase - d * x) / d
    t = 2j * np.pi * grid[:, None] / N
    for _ in range(3):
        gap = h * np.exp(-t * x)
        e = np.angle(gap / gap.mean(axis=0))
        w = grid - grid.mean()
        x += N / (2 * np.pi) * (w @ e) / (w @ w)
    return near(x)


def locate(m, u, v):
    a, s, b = np.linalg.svd(m, full_matrices=False)
    rank = int((s > 1).sum())
    a, b = a[:, :rank], b[:rank].T
    choices = []
    for left, grid in [(True, u), (False, v)]:
        for shift in (1, 37, 613):
            sep, w = basis(a if left else b, grid, shift)
            choices.append((sep, left, w))
    sep, left, w = max(choices, key=lambda v: v[0])
    if left:
        x = poles(a @ w, u)
        y = poles((b * s[:rank]) @ np.linalg.inv(w).T, v)
    else:
        x = poles((a * s[:rank]) @ np.linalg.inv(w).T, u)
        y = poles(b @ w, v)
    return np.column_stack([x, y])


def polish(field, p, grid):
    u, v = (2j * np.pi * g / 1080 for g in grid)
    keep = field != 0

    def predict(z):
        a = np.exp(u[:, None] * z[:, 0])
        b = np.exp(v[:, None] * z[:, 1])
        return a, b, a @ b.T

    # Fitted column phases also absorb the unknown choice of origin.
    _a, _b, f = predict(p)
    c = field * f.conj()
    r = np.ones(len(v), complex)
    for _ in range(7):
        l = c @ r
        r = c.conj().T @ l
        r /= np.linalg.norm(r)
    r *= np.sqrt(len(r))

    def gains(f, r, steps):
        c = field * f.conj()
        d = abs(f) ** 2 * keep
        for _ in range(steps):
            l = (c @ r) / (d @ abs(r) ** 2)
            r = (c.conj().T @ l) / (d.T @ abs(l) ** 2)
        return l, r

    l, r = gains(f, r, 12)

    def objective(x):
        a, b, f = predict(x.reshape(-1, 2))
        left, right = gains(f, r, 3)
        R = left[:, None] * right[None, :].conj()
        residual = (R * f - field) * keep
        diff = residual.conj() * R
        dx = np.sum(a * (diff @ b) * u[:, None], axis=0)
        dy = np.sum(b * (diff.T @ a) * v[:, None], axis=0)
        return 0.5 * np.mean(abs(residual) ** 2), np.column_stack(
            [dx.real, dy.real]
        ).ravel() / field.size

    opt = minimize(
        objective,
        p.ravel(),
        jac=True,
        method="L-BFGS-B",
        options={"ftol": 1e-14, "gtol": 1e-9, "maxiter": 20},
    )
    z = opt.x.reshape(-1, 2)
    _, _, f = predict(z)
    return z, f, gains(f, r, 7)


def receiver(data, other, f, keep):
    design = f[:, :, None, :] * other[None, :, :, :].conj()
    design *= keep[:, :, None, None]
    d = design.reshape(len(data), -1, 2)
    y = data.transpose(0, 1, 3, 2).reshape(len(data), -1, 2)
    tr = d.conj().swapaxes(-2, -1)
    return np.linalg.solve(tr @ d, tr @ y).swapaxes(-2, -1)


def read_data(m, uv, cal, verbose=True):
    keep = np.any(m != 0, axis=(2, 3))
    fields, left, right = demix(m, maps=True)
    coords = []
    ideal = []
    for h, d in enumerate(fields):
        fit = complete(d, cal)
        points = locate(fit, *uv)
        points, response, (l, r) = polish(d, points, uv)
        coords.append(points)
        ideal.append(response)
        left[:, :, h] *= l[:, None]
        right[:, :, h] *= r[:, None]
    F = np.stack(ideal, axis=2)
    dual = m.conj().transpose(1, 0, 3, 2)
    for _ in range(4):
        left = receiver(m, right, F, keep)
        right = receiver(dual, left, F.conj().transpose(1, 0, 2), keep.T)
    predicted = np.einsum("iar,ijr,jbr->ijab", left, F, right.conj())
    error = (predicted[keep] - m[keep]) * 800
    peak = max(abs(error.real).max(), abs(error.imag).max())
    rms = np.sqrt(np.mean(abs(error) ** 2) / 2)
    if verbose:
        print(
            "point sets",
            list(map(len, coords)),
            "observed blocks",
            keep.sum(),
            "peak count error",
            peak,
            "rms",
            rms,
            flush=True,
        )
    assert peak < 1 and rms < 0.3
    return coords


def blocks(path):
    image = cv2.imread(str(path), cv2.IMREAD_UNCHANGED)
    assert image.shape == (480, 960) and image.dtype == np.uint16
    present = image != 0
    a = (image.astype(float) - 32768) * present / 800
    z = a[:, :480] + 1j * a[:, 480:]
    m = z.reshape(240, 2, 240, 2).transpose(0, 2, 1, 3)
    return m


@lru_cache(maxsize=1)
def layout(root):
    # Each image contributes two independent signal spaces per arm.
    with (root / "array.json").open() as stream:
        physical = np.array(json.load(stream))
    left, right = [], []
    for path in sorted(root.glob("*.png")):
        for field in demix(blocks(path)):
            m = complete(field, path.name.startswith("cal_"))
            a, s, b = np.linalg.svd(m, full_matrices=False)
            rank = (s > 1).sum()
            left.append(a[:, :rank])
            right.append(b[:rank].T)
    return np.array([identify(left, physical[0]), identify(right, physical[1])])


def groups(path, verbose=False):
    uv = layout(path.parent)
    m = blocks(path)
    if verbose:
        print(path.name, flush=True)
    return read_data(m, uv, path.name.startswith("cal_"), verbose)
