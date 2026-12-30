"""Identify the balanced readout from the impulse chart, then invert each sample exactly."""

import json
from functools import lru_cache

import cv2
import numpy as np

DIMS = (60, 80, 96)
DEPTHS = (7, 8, 8)
ANGLES = np.array([-0.69, -0.53, -0.39, 0.39, 0.53, 0.69])


def align(data, idx):
    d, e, h, k = idx.T
    j = (d[:, None] * np.arange(80) + h[:, None]) % 80
    l = (e[:, None] * np.arange(96) + k[:, None]) % 96
    return data[np.arange(60)[:, None, None], j[:, :, None], l[:, None, :]]


def clock_maps(c):
    # The undisturbed calibration has exactly orthogonal slabs. Fix the
    # global cyclic/reflection frame to slab zero. Use cross-correlations
    # to find compatible clocks, then enforce the pair tests jointly.
    a = np.arange(80)
    b = np.arange(96)
    ref = np.fft.rfft2(c[0])
    modes = []
    tol = 1e-4
    for d in [-1, 1]:
        for e in [-1, 1]:
            frame = c[1:, (a * d) % 80][:, :, (b * e) % 96]
            score = np.fft.irfft2(ref.conj() * np.fft.rfft2(frame)) / 80
            ii, jj, kk = np.nonzero(abs(score) < tol)
            modes.append(
                np.column_stack(
                    (
                        ii,
                        np.full(len(ii), d),
                        np.full(len(ii), e),
                        d * jj % 80,
                        e * kk % 96,
                    )
                )
            )
    entries = np.vstack(modes)
    sizes = np.bincount(entries[:, 0], minlength=59)
    assert sizes.min() > 0
    order = sizes.argsort()

    def match(i):
        p = entries[entries[:, 0] == i, 1:]
        j = (p[:, 0, None] * a + p[:, 2, None]) % 80
        k = (p[:, 1, None] * b + p[:, 3, None]) % 96
        return p, c[i + 1, j[:, :, None], k[:, None, :]].reshape(len(p), -1)

    params, first = match(order[0])
    candidates = first[:, None, :]
    labels = params[:, None, :]
    branches = []
    for t, u in enumerate(order[1:], 1):
        opts, stage = match(u)
        products = candidates.reshape(-1, 80 * 96) @ stage.T
        valid = (
            (abs(products) / 80 < tol).reshape(len(candidates), t, len(stage)).all(1)
        )
        v, w = np.where(valid)
        assert len(v) > 0
        branches.append(len(v))
        candidates = np.concatenate([candidates[v], stage[w, None, :]], axis=1)
        labels = np.concatenate([labels[v], opts[w, None, :]], axis=1)
    assert len(labels) == 1
    print("Slab clock alternatives", sizes.sum(), "paths", branches[:5], flush=True)
    return np.vstack([[1, 1, 0, 0], labels[0, order.argsort()]])


def fourth(t):
    # G_ij = sum_l tr(A_i A_l^T A_j A_l^T), each A_i a slice.
    # Chunk the sum over l for a smaller memory footprint.
    n, m, p = t.shape
    x = t.reshape(n * m, p)
    gram = np.zeros((n, n))
    for start in range(0, n, 12):
        z = x @ x[start * m : (start + 12) * m].T
        b = z.reshape(n, m, -1, m).transpose(0, 2, 1, 3)
        gram += b.reshape(n, -1) @ b.transpose(0, 1, 3, 2).reshape(n, -1).T
    return np.linalg.eigh(gram)


def transform(e, mats):
    for i, u in enumerate(mats):
        e = np.moveaxis(np.tensordot(u, e, axes=(1, i)), 0, i)
    return e


def rotations(e, c):
    left = []
    right = []
    for i in range(3):
        a, b = fourth(np.moveaxis(e, i, 0))
        d, f = fourth(np.moveaxis(c, i, 0))
        left.append(b.T)
        right.append(f.T)
    # In respective eigenbases the two calibration arrays now agree
    # up to a rank-one pattern of signs. Determine one sign per mode
    # coordinate, leaving an irrelevant choice of overall signs.
    score = transform(e, left) * transform(c, right)
    signs = []
    for i in range(3):
        u = np.moveaxis(score, i, 0).reshape(DIMS[i], -1)
        signs.append(np.sign(np.linalg.eigh(u @ u.T)[1][:, -1]))
    if np.einsum("ijk,i,j,k", score, *signs) < 0:
        signs[0] *= -1
    ops = [y.T @ (x * s[:, None]) for x, y, s in zip(left, right, signs)]
    before = np.linalg.norm(transform(e, ops) - c)
    # Refine the rotations by conditional orthogonal least squares.
    for _ in range(3):
        for i in range(3):
            fixed = ops.copy()
            fixed[i] = np.eye(DIMS[i])
            pred = np.moveaxis(transform(e, fixed), i, 0).reshape(DIMS[i], -1)
            dst = np.moveaxis(c, i, 0).reshape(DIMS[i], -1)
            u, _, v = np.linalg.svd(dst @ pred.T)
            ops[i] = u @ v
    print("Pulse fit", before, "to", np.linalg.norm(transform(e, ops) - c), flush=True)
    return ops


def separate(z, depth):
    # Count the zeros restored by undoing each possible output pair.
    n = len(z)
    l, r = np.triu_indices(n, 1)
    gates = []
    minimum = []

    def merit(x):
        return np.count_nonzero(abs(x) < 0.0004, axis=1)

    for _ in range(depth):
        x, y = z[l], z[r]
        baseline = merit(x) + merit(y)
        diff = []
        for theta in ANGLES:
            c, s = np.cos(theta), np.sin(theta)
            u, v = x * c + y * s, y * c - x * s
            diff.append(merit(u) + merit(v) - baseline)
        diff = np.array(diff)
        best = diff.argmax(0)
        matrix = np.full((n, n), -1000)
        matrix[l, r] = matrix[r, l] = diff.max(0)
        second = np.full((n, n), -1000)
        second[l, r] = second[r, l] = np.sort(diff, axis=0)[-2]
        first = matrix.argmax(1)
        gap = np.sort(np.hstack((matrix, second)), axis=1)[:, -2:]
        assert np.array_equal(first[first], np.arange(n)) and np.all(
            gap[:, 1] > gap[:, 0]
        )
        minimum.append((gap[:, 1] - gap[:, 0]).min())
        idx = r == first[l]
        a, b, p = l[idx], r[idx], ANGLES[best[idx]]
        c, s = np.cos(p)[:, None], np.sin(p)[:, None]
        z[a], z[b] = c * z[a] + s * z[b], c * z[b] - s * z[a]
        gates.append((a, b, p))

    rows = abs(z).argmax(1)
    signs = np.sign(z[np.arange(n), rows])
    assert len(np.unique(rows)) == n
    err = np.max(abs(z - np.eye(n)[rows] * signs[:, None]))
    print(
        "Axis",
        n,
        "coupler margin",
        min(minimum),
        "signed permutation residual",
        err,
        flush=True,
    )
    assert err < 0.001
    # Conjugate through the signed permutation to regain the physical
    # lower-before-upper convention, which matters for integer rounding.
    levels = []
    for a, b, p in gates:
        i, j = rows[a], rows[b]
        angle = p * signs[a] * signs[b] * np.sign(j - i)
        levels.append((np.minimum(i, j), np.maximum(i, j), angle))
    return levels, (rows.argsort(), signs[rows.argsort()])


def undo_lines(q, slots):
    for i, (line, sign) in enumerate(slots):
        p = np.moveaxis(q, i, 0)
        p[:] = sign[:, None, None] * p[line]
    return q


def step(q, i, stage, analog=False):
    a, b, angle = stage
    p = np.moveaxis(q, i, 0)
    if analog:
        u = np.cos(angle)[:, None, None]
        v = np.sin(angle)[:, None, None]
        p[a], p[b] = u * p[a] + v * p[b], u * p[b] - v * p[a]
    else:
        h = np.tan(angle / 2)[:, None, None]
        v = np.sin(angle)[:, None, None]
        p[a] += np.rint(h * p[b])
        p[b] -= np.rint(v * p[a])
        p[a] += np.rint(h * p[b])


def schedule(e, c, axes):
    # Without rounding, different modes commute. Undo one integer
    # stage and compare to the continuous prediction for that depth.
    x = e.copy()
    for i, levels in enumerate(axes):
        for a, b, p in reversed(levels):
            step(x, i, (a, b, -p), True)
    at = [0, 0, 0]
    result = []
    gaps = []
    for _ in range(sum(DEPTHS)):
        options = []
        for i, levels in enumerate(axes):
            if at[i] == len(levels):
                continue
            gate = levels[at[i]]
            a = c.copy()
            b = x.copy()
            step(a, i, gate)
            step(b, i, gate, True)
            options.append((np.mean((a - b) ** 2), i, a, b))
        options.sort(key=lambda v: v[0])
        v, i, c, x = options[0]
        if len(options) > 1:
            gaps.append(options[1][0] - v)
        result.append((i, axes[i][at[i]]))
        at[i] += 1
    print(
        "Readout order gap",
        min(gaps),
        "inverted pulse residual",
        abs(e - c).max(),
        flush=True,
    )
    assert np.array_equal(e, c)
    return result


@lru_cache(maxsize=1)
def infer(root):
    chart = np.array(json.loads((root / "sensor.json").read_text()))
    e = np.zeros(DIMS)
    e[np.arange(60)[:, None], np.arange(80)[None, :], abs(chart) - 1] = np.sign(chart)
    c = (
        cv2.imread(str(root / "sensor.png"), cv2.IMREAD_UNCHANGED)
        .astype(float)
        .reshape(DIMS)
        - 32768
    )
    clocks = clock_maps(c / 30000)
    c = align(c, clocks)
    solution = [separate(z, d) for z, d in zip(rotations(e, c / 30000), DEPTHS)]
    axes, lines = zip(*solution)
    order = schedule(e * 30000, undo_lines(c, lines), axes)
    return clocks, lines, order


def decode(root, image):
    clocks, lines, order = infer(root)
    data = align(image.reshape(DIMS).astype(float) - 32768, clocks)
    undo_lines(data, lines)
    for i, gate in order:
        step(data, i, gate)
    restored = np.cumsum(data.reshape(480, 960), axis=1) + 32768
    assert restored.min() >= 0 and restored.max() <= 65535
    return restored.astype(np.uint16)
