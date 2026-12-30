"""Recover the guide geometry from the two mosaics."""

from functools import lru_cache
from itertools import product
from pathlib import Path

import cv2
import numpy as np
from scipy.optimize import linear_sum_assignment

N = 135
M = 42


def sense(path):
    frame = cv2.imread(str(path), cv2.IMREAD_UNCHANGED)
    assert frame.dtype == np.uint16 and frame.shape == (7 * N, 6 * N)
    return (
        frame.reshape(7, N, 6, N).transpose(0, 2, 1, 3).reshape(M, -1).T.astype(float)
        - 32768
    ) / 8000


# Five scalar waves give ten pairs of quadratures and a constant.
rank = 21


def spread(z):
    return np.stack(
        [z, z - np.roll(z, 1, axis=1), z - np.roll(z, 4, axis=1), z * z * 8000 / 65536],
        axis=1,
    )


def balance_read(x):
    # Remove the per-flash scale while preserving sample order.
    w, v = np.linalg.eigh(x.T @ x)
    z = v[:, -rank:]
    y = z.copy()
    gain = np.ones(len(y))
    for j in range(120):
        q, _ = np.linalg.qr(y)
        mag = np.linalg.norm(q, axis=1)
        gain /= mag * np.sqrt(len(y) / rank)
        y = z * gain[:, None]
    gram = q @ q.T
    return gram, gain


def sequence(raw):
    # The sample-space projector of each bank has a distinctive pattern.
    # Sort within projector rows, removing the unknown column order.
    z = raw.reshape(9, 15, 9, 15, M).transpose(0, 2, 1, 3, 4).reshape(81, 225, M)
    x = z - z.mean(2, keepdims=True)
    _, v = np.linalg.eigh(x.transpose(0, 2, 1) @ x)
    u = v[:, :, -rank:]
    signature = np.sort(u @ u.transpose(0, 2, 1), axis=2)
    reference = signature[0]
    for _ in range(3):
        cost = np.sum(
            (signature[:, None, :, :] - reference[None, :, None, :]) ** 2, axis=3
        )
        ids = np.array([linear_sum_assignment(q)[1] for q in cost])
        assert np.all(ids[0] == np.arange(M))
        aligned = signature[np.arange(81)[:, None], ids]
        reference = np.median(aligned, axis=0)
    # Once the column order is aligned, use the whole projector row to
    # verify every assignment, without sorting away its column labels.
    projectors = u @ u.transpose(0, 2, 1)
    columns = np.take_along_axis(projectors, ids[:, None, :], axis=2)
    both = np.take_along_axis(columns, ids[:, :, None], axis=1)
    prototype = np.median(both, axis=0)
    full_cost = ((columns[:, None, :, :] - prototype[None, :, None, :]) ** 2).sum(
        axis=3
    )
    assert np.all(full_cost.argmin(2) == ids)
    out = np.take_along_axis(z, ids[:, None, :], axis=2)
    out = out.reshape(9, 9, 15, 15, M).transpose(0, 2, 1, 3, 4).reshape(-1, M)
    return out, ids


def linearize(z):
    # Alternate the common temporal plane and the twelve local responses.
    base = spread(z)
    base -= base.mean(2, keepdims=True)
    coeff = np.array(
        [(1, *v) for v in product([0.095, 0.345], [0.065, 0.225], [-0.35, 0, 0.35])]
    )
    choices = np.broadcast_to(coeff.mean(0), (N * N, 4))
    for step in range(25):
        x = np.einsum("ik,ikj->ij", choices, base)
        eig, v = np.linalg.eigh(x.T @ x)
        d = v[:, :-rank]
        projected = base @ d
        cost = np.einsum(
            "ij,ujk,ik->ui",
            coeff,
            projected @ projected.transpose(0, 2, 1),
            coeff,
            optimize=True,
        )
        chosen = coeff[cost.argmin(1)]
        if np.array_equal(chosen, choices):
            break
        choices = chosen
    else:
        raise ValueError("No stable response estimate")
    x -= x[:, :1]
    return x[:, 1:], choices


def align(root):
    data = [linearize(sequence(sense(root / f"earth_{m}.png"))[0])[0] for m in range(2)]
    (a, g), (b, h) = map(balance_read, data)
    D = ((np.sort(a, axis=1)[:, None] - np.sort(b, axis=1)[None]) ** 2).sum(-1)
    rows = D.argmin(1)
    assert len(np.unique(rows)) == M - 1 and D.min(1).max() < 1e-7
    return data[0] * g, data[1][:, rows] * h[rows]


def triplet(data, axis):
    ids = np.arange(N * N).reshape(N, N).swapaxes(0, axis).reshape(-1, 3)
    q, _ = np.linalg.qr(data[ids].transpose(0, 2, 1))
    return ids.ravel().argsort() // 3, q


def resolve(root):
    # The horizontal and vertical triplets share one physical guide.
    arm0, arm1 = align(root)
    h, H = triplet(arm0, 0)
    v, V = triplet(arm1, 1)
    x, y = H[h], V[v]
    u, s, w = np.linalg.svd(x.transpose(0, 2, 1) @ y)
    assert s[:, 0].min() > 0.9999 and s[:, 1].max() < 0.9999
    return (x @ u[:, :, :1] + y @ w[:, :1].transpose(0, 2, 1))[:, :, 0]


def balance(x):
    w, v = np.linalg.eigh(x.T @ x)
    assert w[-21] > 1e4 * w[-22]
    feature = x @ v[:, -21:]
    feature /= np.linalg.norm(feature, axis=1, keepdims=True)
    for _ in range(35):
        gram = feature.T @ feature
        lower = np.linalg.cholesky(gram)
        feature = np.linalg.solve(lower, feature.T).T
        feature /= np.linalg.norm(feature, axis=1, keepdims=True)
    return feature


def neighbors(y):
    m = len(y)
    data = np.asarray(y, dtype=np.float32, order="C")
    sets = []
    for block in np.array_split(np.arange(m), 32):
        score = data[block] @ data.T
        np.abs(score, out=score)
        score[np.arange(len(block)), block] = 0
        ids = []
        for _ in range(4):
            take = score.argmax(1)
            ids.append(take)
            score[np.arange(len(block)), take] = 0
        sets.append(np.stack(ids, axis=1))
    return np.vstack(sets).reshape(m, 2, 2)


def layout(edge):
    # The strongest two correlation pairs each give undirected cycles.
    # Complete every elementary square. Three pinned inputs fix the basis.
    def walk(axis):
        line = [0, edge[0, axis, 0]]
        for i in range(2, N + 1):
            a, b = edge[line[-1], axis]
            assert line[-2] in (a, b)
            line.append(b if a == line[-2] else a)
        assert line[-1] == 0 and len(set(line)) == N
        return line[:-1]

    frame = np.zeros((N, N), int)
    frame[0, :] = walk(1)
    frame[:, 0] = walk(0)
    for i in range(1, N):
        for j in range(1, N):
            (frame[i, j],) = set(edge[frame[i - 1, j], 0]) & set(
                edge[frame[i, j - 1], 1]
            )
    assert len(np.unique(frame)) == N * N
    for dim in range(2):
        predicted = np.stack(
            [np.roll(frame, offset, axis=dim) for offset in [-1, 1]], axis=-1
        )
        assert np.array_equal(
            np.sort(edge[frame, dim], axis=-1), np.sort(predicted, axis=-1)
        )
    basis = np.vstack([np.argwhere(frame == k)[0] for k in [N, 1]])
    xy = np.indices((N, N)).reshape(2, -1).T
    a, b = (xy @ basis % N).T
    order = frame[a, b]
    assert len(np.unique(order)) == N * N
    return order


@lru_cache(maxsize=4)
def calibration(root):
    return layout(neighbors(balance(resolve(root))))


@lru_cache(maxsize=12)
def image(path):
    path = Path(path)
    pic = cv2.imread(str(path))
    if not path.name.startswith("view_"):
        return pic
    order = calibration(path.parent)
    tiles = pic.reshape(N, 8, N, 8, 3).swapaxes(1, 2).reshape(-1, 8, 8, 3)
    return tiles[order].reshape(N, N, 8, 8, 3).swapaxes(1, 2).reshape(N * 8, N * 8, 3)
