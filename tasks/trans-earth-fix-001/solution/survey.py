"""Recover a direction catalog from six unlabeled photometric scans."""

import ctypes
import json
import subprocess
from itertools import combinations, permutations, product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy import fft


def compile_reader(folder):
    so = Path(folder) / "sky.so"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-shared",
            "-fPIC",
            str(Path(__file__).with_name("survey.cpp")),
            "-o",
            str(so),
        ],
        check=True,
    )
    lib = ctypes.CDLL(str(so))
    d = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    i = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    lib.closures.argtypes = [ctypes.c_int, ctypes.c_double, d, d, d, ctypes.c_int, i]
    lib.closures.restype = ctypes.c_int
    lib.nearby_shell.argtypes = [
        ctypes.c_int,
        d,
        d,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
        i,
        d,
    ]
    lib.nearby_shell.restype = None
    lib.cloud.argtypes = [
        ctypes.c_int,
        d,
        d,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_int,
        d,
    ]
    lib.cloud.restype = ctypes.c_int
    return lib


def identify(q, verbose):
    # A common offset appears in three signed triple histograms.
    # The three base scans occur twice each, the longer ones once.
    scale = 2**23

    def spectrum(x):
        n = np.rint(x * scale).astype(int)
        return fft.rfft(np.bincount(n % scale, minlength=scale).astype("f")).real.copy()

    spectra = [spectrum(row) for row in q]
    peaks = []
    for ind in combinations(range(len(spectra)), 3):
        a, b, c = [spectra[j] for j in ind]
        score = fft.irfft(a * b * c)
        peak = np.argmax(score[: scale // 2])
        strength = (score[peak] - np.mean(score)) / np.std(score)
        peaks.append((float(strength), ind, peak / scale))
    peaks.sort(reverse=True)
    if verbose:
        print("Top triples", peaks[:4])
    selected = peaks[:3]
    counts = np.bincount([i for _, ind, _ in selected for i in ind], minlength=6)
    first = np.flatnonzero(counts == 2)
    assert len(first) == 3 and sum(counts == 1) == 3
    ids = []
    centers = []
    for i, j in zip(first, np.roll(first, -1)):
        [(ind, x)] = [(t, v) for _, t, v in selected if i in t and j in t]
        [other] = set(ind) - {i, j}
        ids.append(other)
        centers.append(x)
    return np.r_[first, ids], centers


def pair_links(lib, a, b, c, approx, verbose):
    buffer = np.empty((2000000, 3), np.int32)
    found = lib.closures(len(a), approx, a, b, c, len(buffer), buffer)
    assert found > 0
    x, y, z = buffer[:found].T
    e = c[z] - a[x] - b[y]
    e -= np.rint(e - approx)
    # A sparse, unbinned cluster is visible at high resolution.
    idx = np.rint((e - approx) * 1e11).astype(int) + 31000
    peak = np.argmax(np.bincount(idx))
    phase = np.median(e[abs(idx - peak) <= 2])
    sel = abs(e - phase) < 5e-11
    if verbose:
        print("refined", phase, "surviving", sel.sum())
    triples = np.stack((x[sel], y[sel], z[sel]), axis=-1)
    return [triples, triples ^ 1]


def join(A, B, C):
    adj = {}
    for y, z, v in B:
        adj.setdefault(y, []).append((z, v))
    close = {}
    for z, x, w in C:
        close.setdefault((z, x), []).append(w)
    return [
        (x, y, z, u, v, w)
        for x, y, u in A
        for z, v in adj.get(y, [])
        for w in close.get((z, x), [])
    ]


def rough(points, base):
    # Register the unknown common bias by evaluating spherical integrals
    # of the phase histogram over a range of trial optical frequencies.
    size = 72
    index = np.rint(points * size).astype(int) % size
    counts = np.bincount(np.ravel_multi_index(index.T, (size,) * 3), minlength=size**3)
    rho = fft.rfftn(counts.reshape((size,) * 3).astype("f")).real.copy()
    h = fft.fftfreq(size, 1 / size).astype("f")
    k = np.asarray(np.meshgrid(h, h, abs(h[: size // 2 + 1]), indexing="ij"))
    mag = np.sqrt(np.sum((base.astype("f").T @ k.reshape(3, -1)) ** 2, axis=0)).reshape(
        rho.shape
    )
    rho[0, 0, 0] = 0.0
    candidates = []
    for f in np.linspace(0.96, 1.04, 115):
        response = fft.irfftn(rho * np.sinc(2 * np.float32(f) * mag))
        i = np.unravel_index(response.argmax(), response.shape)
        candidates.append((response[i] * f, f, i))
    best, freq, pos = max(candidates)
    bias = h[list(pos)] / size
    if bias[0] < 0:
        bias = -bias
    return best, freq, bias.astype(float)


def fit(lib, points, base, freq, bias, verbose):
    # The unwrapped coordinates are on an ellipsoid with unknown center
    # and symmetric positive-definite distortion. Generate a thick shell
    # around the initial sphere to obtain likely integer lifts.
    inv = np.linalg.inv(base)
    G = inv.T @ inv
    span = np.ceil(1.06 * np.linalg.norm(base, axis=1) + 1).astype(int)
    slab = np.empty((2000000, 3))
    count = lib.cloud(
        len(points),
        np.ascontiguousarray(points - bias),
        G,
        *span[:2],
        freq,
        0.008,
        len(slab),
        slab,
    )
    assert count > 0
    q = slab[:count] @ inv.T
    a = np.column_stack((q, q * q, 2 * q * np.roll(q, -1, axis=1)))
    b = np.sum(q * q, axis=1) - freq**2
    # The fixed constant term sets the overall scale of the quadric.
    # Maximize soft inlier count using a progressively narrower kernel.
    x = np.zeros(9)
    for width in [
        0.0020,
        0.0013,
        0.00085,
        0.0005,
        0.0003,
        0.00015,
        0.00006,
        0.00002,
        1e-6,
        1e-8,
        1e-10,
    ]:
        active = abs(a @ x - b) < 4.5 * width
        a, b = a[active], b[active]
        for _ in range(4):
            u = (a @ x - b) / width
            w = np.exp(-0.5 * u * u)
            g = (w * u) @ a
            H = a.T @ (a * (w * (1 - u * u))[:, None])
            eig = np.linalg.eigvalsh(H)
            update = -np.linalg.solve(
                H + np.eye(9) * max(0.0, max(1e-8, eig[-1] * 0.11) - eig[0]), g
            )
            x += width * update / max(1.0, np.linalg.norm(update) * 1.5)
            if np.linalg.norm(update) < 0.005:
                break
        if verbose:
            print(width, len(a), np.sum(abs(a @ x - b) < 1e-9), np.linalg.norm(x))
    assert len(a) == 5000
    # The final support has one lift per star. Refit the ellipsoid,
    # translate it to its center and take its unique positive square root.
    x, _, rank, _ = np.linalg.lstsq(a, b, rcond=None)
    assert rank == 9
    h = np.eye(3) - np.diag(x[3:6])
    i = np.arange(3)
    h[i, (i + 1) % 3] = -x[6:]
    h[(i + 1) % 3, i] = -x[6:]
    center = np.linalg.solve(h, x[:3]) / 2
    val, v = np.linalg.eigh(h)
    dilation = (v * np.sqrt((freq**2 + center @ h @ center) / val)) @ v.T
    shift = bias + base @ center
    f = np.trace(dilation) / 3
    assert 0.96 <= f <= 1.04 and np.max(abs(np.linalg.eigvalsh(dilation) - f)) <= 0.001
    assert 0 < shift[0] < 0.5
    if verbose:
        print("fitted", shift, dilation)
    return dilation, shift


def catalog(path, verbose=False):
    base = np.array([[8.81, 2.27, -3.1], [-2.24, 9.21, 2.57], [2.63, -2.76, 10.93]])
    survey = np.array(json.loads(path.read_text()))
    assert survey.shape == (6, 5000)
    n = survey.shape[1]
    values = np.arccos(survey) / (2 * np.pi)
    q = (values[:, :, None] * [1, -1]).reshape(6, -1)
    with TemporaryDirectory() as folder:
        lib = compile_reader(folder)
        order, centers = identify(q, verbose)
        q = q[order]
        pairs = [
            pair_links(lib, q[i], q[(i + 1) % 3], q[i + 3], centers[i], verbose)
            for i in range(3)
        ]
        selections = [join(*t) for t in product(*pairs)]
        if verbose:
            print("loop counts", list(map(len, selections)))
        loops = np.array([x for group in selections for x in group])
        points = q[np.arange(3), loops[:, :3]]
        ratings = []
        for perm in permutations(range(3)):
            score, freq, bias = rough(points[:, perm], base)
            ratings.append((score, perm, freq, bias))
        ratings.sort(reverse=True)
        if verbose:
            print("Registration scores", [(p, float(s)) for s, p, _, _ in ratings])
        _, perm, freq, bias = ratings[0]
        points = points[:, perm]
        dilation, bias = fit(lib, points, base, freq, bias, verbose)
        base = base @ dilation
        t = points - bias
        inv = np.linalg.inv(base)
        G = inv.T @ inv
        span = np.ceil(np.linalg.norm(base, axis=1) + 1).astype(int)
        counts = np.zeros(len(t), np.int32)
        out = np.zeros_like(t, order="C")
        lib.nearby_shell(
            len(t), np.ascontiguousarray(t), G, *span[:2], 1e-11, counts, out
        )
        if verbose:
            print("count", np.unique(counts, return_counts=True))
        good = np.flatnonzero(counts)
        assert len(good) == n and np.max(counts) == 1
        for col in loops[good].T:
            assert np.array_equal(np.sort(col // 2), np.arange(n))
        stars = out[good] @ inv.T
        stars /= np.linalg.norm(stars, axis=1, keepdims=True)
        # For each scan in the initial order, all residual phases must be
        # a single common delay modulo one, including the three long arms.
        phases = stars @ base.T
        phases = phases[:, np.argsort(perm)]
        expected = np.column_stack((phases, phases + np.roll(phases, -1, axis=1)))
        delta = q[np.arange(6), loops[good]] - expected
        delay = np.angle(np.mean(np.exp(2j * np.pi * delta), axis=0)) / (2 * np.pi)
        residual = delta - delay
        error = np.max(abs(residual - np.rint(residual)))
        if verbose:
            print("Maximum phase residual in cycles", error)
        assert error < 1e-11
        return stars
