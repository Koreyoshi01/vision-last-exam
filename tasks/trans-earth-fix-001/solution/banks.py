"""Register scheduled readout rows and invert the balanced amplifier network."""

import itertools
from functools import lru_cache

import cv2
import numpy as np
from scipy.optimize import linear_sum_assignment

N = 240


def banks():
    bits = np.arange(8)
    m = np.broadcast_to(np.eye(8), (4096, 8, 8)).copy()
    settings = np.array(list(itertools.product([-1, 1], repeat=12))).reshape(
        4096, 3, 4, 1
    )
    for t in range(3):
        i = bits[(bits & (1 << t)) == 0]
        j = i | (1 << t)
        angle = 0.67 * settings[:, t]
        c, s = np.cos(angle), np.sin(angle)
        x, y = m[:, i], m[:, j]
        m[:, i], m[:, j] = x * c - y * s, x * s + y * c
    return m


def read(root):
    measured = np.stack(
        [
            cv2.imread(str(path), cv2.IMREAD_UNCHANGED)
            for path in sorted(root.glob("lamp_*.png"))
        ]
    )
    data = (measured.astype(float) - 32768).reshape(16, 30, 8, 3, 48, 5)
    return data.transpose(1, 3, 5, 2, 0, 4)


def candidates(y):
    # Panels split into scans of 48 temporal samples. Shifted correlation
    # of a central lane and an early/late lane. Omit DC and normalize.
    x = np.fft.rfft(y - y.mean(axis=-1, keepdims=True))
    a = x[1].transpose(3, 0, 1, 2).reshape(25, 40, 16)
    b = x[[0, 2]].transpose(4, 0, 1, 2, 3).reshape(25, 80, 16)

    def corr(u):
        return np.fft.irfft(
            (u @ b.transpose(0, 2, 1))
            .reshape(25, 5, 8, 2, 5, 8)
            .transpose(3, 1, 4, 0, 2, 5),
            axis=3,
        ) / (16 * 48)

    h = np.stack([corr(a), corr(a.conj())], axis=3).reshape(2, -1, 8, 8)
    return h


def pick(x, b):
    # Score each bank by its ability to concentrate these covariance profiles.
    v = (x.transpose(0, 2, 1) @ x).reshape(-1, 64)
    # dir.T x.T x dir
    t = v.T @ v
    q = np.einsum("aid,ajd->adij", b, b).reshape(-1, 64)
    v = ((q @ t) * q).sum(1).reshape(4096, 8).sum(1)
    first, second = np.partition(v, -2)[-1:-3:-1]
    return v.argmax(), (first - second) / first


def estimate(y):
    b = banks()
    result = []
    scores = []
    for group in y:
        h = candidates(group)
        indexes, gaps = zip(
            *[
                pick(x, b)
                for x in [h[0], h.transpose(0, 1, 3, 2).reshape(-1, 8, 8), h[1]]
            ]
        )
        result.append(b[list(indexes)])
        scores.append(gaps)
    assert np.min(scores) > 0.001
    return np.stack(result).transpose(1, 0, 2, 3)


def shuffle(y, m):
    return np.take_along_axis(y, m[:, :, None, :, None, None], axis=0)


def pair_strength(y):
    # [block,t,lane,row,im,h] -> [t,block,row,f,lane,im]
    x = y.transpose(1, 0, 3, 2, 4, 5).reshape(3, 240, 5, 16, 48)
    x = x / x.std(axis=(2, 3, 4), keepdims=True)
    z = np.fft.rfft(x, axis=-1)[..., 1:-1].transpose(0, 1, 4, 2, 3)
    gram = z.conj().swapaxes(-1, -2) @ z
    g = gram.real
    i, j = np.triu_indices(16, 1)
    v = g[:, :, :, i, j].reshape(3, 240, -1)
    v /= np.linalg.norm(v, axis=-1, keepdims=True)
    return v[[0, 2]] @ v[1].T


def findslots(y):
    x = pair_strength(y)
    layers = x.reshape(2, 30, 8, 30, 8).transpose(0, 2, 4, 1, 3)
    result = np.broadcast_to(np.arange(30)[:, None, None], (30, 3, 8)).copy()
    for a in range(8):
        for p in range(2):
            result[:, 2 * p, a] = linear_sum_assignment(-layers[p, a, 0].T)[1]
        result[:, 1, a] = linear_sum_assignment(-layers[:, 0, a].sum(0))[1]
    for _ in range(8):
        old = result.copy()
        for a in range(1, 8):
            for p in range(2):
                total = sum(m[:, result[:, 1, k]] for k, m in enumerate(layers[p, a]))
                result[:, 2 * p, a] = linear_sum_assignment(-total.T)[1]
        for a in range(1, 8):
            total = sum(
                layers[p, b, a][result[:, p * 2, b]] for p in range(2) for b in range(8)
            )
            result[:, 1, a] = linear_sum_assignment(-total)[1]
        if np.array_equal(result, old):
            break
    return result


def cycle(data, ix):
    flat = data.transpose(0, 1, 3, 4, 2, 5).reshape(30, 3, 8, data.shape[4], 240)
    mod = np.take_along_axis(flat, ix[:, :, :, None, :], axis=-1)
    return mod.reshape(30, 3, 8, data.shape[4], 5, 48).transpose(0, 1, 4, 2, 3, 5)


def profile(u):
    x = u.reshape(-1, 5, 5, 2, 48, 8, 8).transpose(5, 1, 0, 6, 2, 3, 4).copy()
    x[..., 0, :] = x[..., 0, -np.arange(48)]
    x = x * x
    x = x - x.mean(-1, keepdims=True)
    f = np.fft.rfft(x, axis=-1)
    a = f.transpose(6, 0, 1, 2, 3, 4, 5).reshape(25, 40, -1)
    b = f[..., ::-1, :].transpose(6, 0, 1, 2, 3, 4, 5).reshape(25, 40, -1)
    r = a.conj() @ a.transpose(0, 2, 1)
    t = a @ b.transpose(0, 2, 1)
    return np.fft.irfft(np.stack([r, t], axis=-1), axis=0).transpose(1, 2, 3, 0)


def estimate_lanes(array):
    # [3,40,40,2,48] For each hidden lane and visible row select a visible
    # lane, reversal and clock zero. Start with the first row as reference.
    H = array.reshape(3, 40, 8, 5, 2, 48)
    mi = np.arange(3)[:, None, None]
    row = np.arange(8)
    step = np.arange(96)

    def fit(score):
        # shape 3,5,8,5,2,48
        scores = score.transpose(0, 2, 1, 3, 4, 5).reshape(24, 5, 5, 96)
        level = scores.max(-1)
        f = np.stack([linear_sum_assignment(-x)[1] for x in level])
        peak = scores[np.arange(24)[:, None], np.arange(5), f].argmax(-1)
        return f.reshape(3, 8, 5), peak.reshape(3, 8, 5)

    lane, mode = fit(H[:, :5])
    for _ in range(5):
        vis = lane + 5 * row[None, :, None]
        z = np.zeros((3, 5, 8, 5, 2, 48))
        for a in row:
            score = H[mi[:, :, 0], vis[:, a]]
            score[:, :, a] = 0
            q = mode[:, a, :, None]
            sign = 1 - 2 * (step // 48)
            option = step // 48 ^ (q // 48)
            label = 48 * option + (step - sign * (1 - 2 * (q // 48)) * q) % 48
            z += np.take_along_axis(
                score.reshape(3, 5, 8, 5, 96), label[:, :, None, None, :], axis=-1
            ).reshape(z.shape)
        lane2, mode2 = fit(z)
        if np.array_equal(lane, lane2) and np.array_equal(mode, mode2):
            break
        lane, mode = lane2, mode2
        lane[:, 0] = np.arange(5)
        mode[:, 0] = 0
    return (
        48 * lane[:, :, :, None]
        + (np.arange(48) * (1 - 2 * (mode // 48))[:, :, :, None] - mode[:, :, :, None])
        % 48
    ).reshape(3, 8, 240)


def estimate_readout(y):
    blocks = []
    for group in y:
        group = group / group.std(axis=(-1, -2), keepdims=True)
        h = candidates(group).reshape(2, 5, 5, 2, 48, 8, 8)
        g = h.transpose(0, 2, 1, 3, 4, 6, 5).copy()
        g[:, :, :, 1] = g[:, :, :, 1, -np.arange(48)]
        m = np.array([profile(g[0]), profile(h), profile(g[1])])
        blocks.append(estimate_lanes(m))
    return np.stack(blocks)


@lru_cache(maxsize=2)
def inv(root):
    data = read(root)
    data = shuffle(data, findslots(data))
    y = cycle(data, estimate_readout(data))
    m = estimate(y)
    values = np.einsum("tbij,btgink->nbjkgt", m, y) * 0.92 / 80000
    values = values.reshape(16, N, N, 3)
    return dict(zip(sorted(root.glob("lamp_*.png")), values))


def capture(path):
    return inv(path.parent)[path].copy()
