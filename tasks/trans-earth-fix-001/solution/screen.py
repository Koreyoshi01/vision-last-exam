"""Recover the laboratory phase offsets before identifying the spatial modes."""

import numpy as np

K = np.array(
    [
        [17.34, -11.05, 8.17],
        [32.19, -12.83, 8.49],
        [16.96, 5.83, 7.04],
        [17.19, -9.93, 26.13],
        [1.98, 4.11, -6.11],
        [9.05, -7.52, -23.86],
        [-14.54, 2.21, 17.31],
        [-18.65, -19.84, -7.72],
    ]
)


def principal(c):
    v = np.linalg.eigh(c)[1][:, -1]
    return v / v[0] * abs(v[0]) / abs(v)


def align(f):
    n = f.shape[1]
    a = abs(f).reshape(8, -1)
    a -= a.mean(0)
    g = a @ a.T
    np.fill_diagonal(g, 0)
    other = g.argmax(1)
    assert np.all(other[other] == np.arange(8))
    pair = np.array([(i, j) for i, j in enumerate(other) if i < j])
    ix = pair.ravel()
    c = f[ix]
    phi = np.ones((8, n), complex)
    flat = []
    for i in range(0, 8, 2):
        phase = principal(-c[i + 1] * c[i].conj())
        phi[i + 1] = phase
        z = c[i] + c[i + 1] * phase[:, None].conj() * phase[None, :]
        if i:
            corr = principal(z * flat[0].conj())
            phi[i : i + 2] *= corr
        flat.append(z)
    theta = np.full((4, n), np.pi / 4)
    diff = np.eye(4) - 0.25
    for it in range(92):
        u, v = np.cos(theta), np.sin(theta)
        gain = np.stack([u, v], axis=1).reshape(8, n)
        z = phi.conj() * gain
        data = c * z[:, :, None] * z[:, None, :].conj()
        estimate = data[::2] + data[1::2]
        err = estimate - estimate.mean(0)
        x = data[1::2] * (u / v)[:, :, None] - data[::2] * (v / u)[:, :, None]
        gradients = np.concatenate((x, -1j * data[1:]), axis=0)
        family = np.r_[np.arange(4), np.arange(1, 8) // 2]
        mat = gradients.transpose(1, 0, 2).copy()
        gram = (mat @ mat.conj().transpose(0, 2, 1)).real * diff[
            family[:, None], family
        ]
        rhs = (gradients.conj() * err[family]).real.sum(2)
        step = np.linalg.solve(gram, rhs.T[:, :, None])[:, :, 0].T
        theta -= 0.81 * step[:4]
        phi[1:] *= np.exp(-0.81j * step[4:])
        if it in (0, 91):
            print("register", it, np.linalg.norm(err), flush=True)
    return (phi / phi[:, :1])[ix.argsort()]


def unscreen(f):
    rel = align(f)
    phase = np.angle(rel[1:]) / (2 * np.pi)
    b = K[1:] - K[:1]
    inv = np.linalg.inv(b[:3])
    bound = np.ceil(np.sum(abs(b[:3]), axis=1) / 2 + 0.5).astype(int)
    offsets = np.stack(np.meshgrid(*(np.arange(-n, n + 1) for n in bound))).reshape(
        3, -1
    )
    shifts = inv @ offsets
    xyz = inv @ phase[:3]
    peak = 0
    nextbest = 1.0
    for i, x in enumerate(xyz.T):
        points = shifts + x[:, None]
        points = points[:, (abs(points) < 0.501).all(0)]
        residual = b[3:] @ points - phase[3:, i, None]
        error = abs(residual - residual.round()).max(0)
        best = error.argmin()
        peak = max(peak, error[best])
        nextbest = min(nextbest, np.partition(error, 1)[1])
        xyz[:, i] = points[:, best]
    print("unwrapping", peak, nextbest)
    assert peak < 0.001 and nextbest > 0.003
    vec = b @ xyz - phase
    lifts = phase + np.rint(vec)
    centered = np.vstack([np.zeros((1, len(lifts[0]))), lifts])
    xyz = np.linalg.lstsq(K - K.mean(0), centered - centered.mean(0), rcond=None)[0]
    z = np.exp(-2j * np.pi * K @ xyz)
    return z[:, :, None] * f * z[:, None, :].conj()
