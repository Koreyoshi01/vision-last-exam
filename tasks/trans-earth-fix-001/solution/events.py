"""Recover calibrated sky point sets from a sparse crossed-arm interferometer."""

import json

import cv2
import numpy as np
from aperture import locate
from demix import maps, split
from relay import inverses, unmix
from tiles import correct, render


def initial_gains(first, second, terms):
    n = len(first[0])
    # Recover a six-port map for both heads together. The two-dimensional
    # space of maps reflects the unknown complex scale shared within a head.
    ca, cb = maps(first.reshape(-1, 6, n), terms[0], 2)
    options = ca + np.exp(2j * np.pi * np.arange(8) / 8)[:, None, None] * cb
    t = options[np.argmin(np.linalg.cond(options))]
    x = first @ t
    y = second @ np.linalg.inv(t).T
    return [
        data.reshape(-1, 6, n) @ np.linalg.pinv(taps)
        for data, taps in zip((x, y), terms)
    ]


def solve_operators(m, mask, feed, target):
    # A sampled pair contains all four polarization entries. The two
    # output rows share a mask, requiring three different fits per port.
    profile = (feed.reshape(480, -1) @ target.T).reshape(80, 6, 480)
    p = profile[:, None]
    w = mask.reshape(80, 3, 2, 480)[:, :, 0, None, :]
    d = (p * w).conj().swapaxes(-1, -2)
    normal = p @ d
    rhs = m.reshape(80, 3, 2, 480) @ d
    return (rhs @ np.linalg.inv(normal)).reshape(80, 6, 6)


def polish(m, initial, coords, uv):
    mask = m != 0
    cut = len(coords[0])
    g = uv * (2j * np.pi / 1080)
    xy = np.vstack(coords)
    n = len(xy)

    # Each physical tap couples to a different sky on each of two modes.
    def fields(p):
        f = np.exp(g @ p.reshape(-1, 2).T).reshape(2, 80, 3, n)
        mats = np.zeros((2, 80, 6, n), complex)
        mats[:, :, :3, :cut] = f[:, :, :, :cut]
        mats[:, :, 3:, cut:] = f[:, :, :, cut:]
        return mats

    terms = fields(xy)
    l, r = initial_gains(*initial, terms)

    def evaluate(p, r, steps):
        a, b = fields(p)
        y = (r @ b).reshape(480, n)
        for step in range(steps):
            l = solve_operators(m, mask, a, y)
            x = (l @ a).reshape(480, n)
            r = solve_operators(m.T, mask.T, b, x)
            y = (r @ b).reshape(480, n)
        return a, b, l, r, x, y

    def gradient_step(p):
        nonlocal r
        a, b, l, r, x, y = evaluate(p, r, 1)
        res = (x @ y.T - m) * mask

        def gradient(f, taps, coupling, opposite, d):
            h = coupling.transpose(0, 2, 1) @ (d.conj() @ opposite).reshape(-1, 6, n)
            return (f * h).reshape(80, 2, 3, n).sum(1).reshape(240, n).T @ taps

        grad = gradient(a, g[0], l, y, res) + gradient(b, g[1], r, x, res.T)
        return grad.real / m.size

    p = xy.copy()
    # Fixed step determined empirically for the spatial frequencies
    # here, in pixel units. Each step re-estimates the receiver gains.
    for _ in range(11):
        p -= gradient_step(p) / 17000

    a, b, l, r, x, y = evaluate(p, r, 2)
    return [p[:cut], p[cut:]], x @ y.T


def read_data(m, uv, cal, verbose=True, measured=None, optics=None):
    keep = np.any(m != 0, axis=(2, 3))
    whole = m.transpose(0, 2, 1, 3).reshape(480, 480)
    whole, initial, p, q = correct(whole, cal)
    positions = [locate(a, b, uv) for a, b in split(*initial)]
    coords, predicted = polish(whole, initial, positions, uv)
    predicted = render(predicted, p, q).reshape(240, 2, 240, 2).transpose(0, 2, 1, 3)
    if measured is None:
        error = (predicted[keep] - m[keep]) * 1050
    else:
        predicted[~keep] = 0
        h, g = [np.linalg.inv(matrix) for matrix in optics]
        rendered = np.empty_like(measured)
        for i in range(2):
            for j in range(2):
                rendered[:, :, i, j] = h @ predicted[:, :, i, j] @ g.conj().T
        error = (rendered - measured) * 1050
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
    assert peak < 12 and rms < 1.5
    return coords


def detector(path):
    image = cv2.imread(str(path), cv2.IMREAD_UNCHANGED)
    from sensor_decode import decode

    image = decode(path.parent, image)
    assert image.shape == (480, 960) and image.dtype == np.uint16
    a = (image.astype(float) - 32768) / 1050
    z = a[:, :480] + 1j * a[:, 480:]
    m = z.reshape(240, 2, 240, 2).transpose(0, 2, 1, 3)
    return m


def groups(path, verbose=False):
    uv = np.array(json.loads((path.parent / "array.json").read_text()))
    measured = detector(path)
    m = unmix(path.parent, measured, verbose)
    if verbose:
        print(path.name, flush=True)
    return read_data(
        m, uv, path.name.startswith("cal_"), verbose, measured, inverses(path.parent)
    )
