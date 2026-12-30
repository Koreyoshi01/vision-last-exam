"""Recover integer plates from the display stack by blind system identification."""

import math
from itertools import product

import numpy as np
from plate_monitor import unscramble
from scipy.linalg import eigh

N, M, S = 35, 56, 67
WIDTH, TAPS = 6, 3
MU = 2500 / S**2


def lift(u, decay):
    p, q = decay
    fy = np.exp(-2j * np.pi * np.fft.fftfreq(S))[None, :, None]
    fx = np.exp(-2j * np.pi * np.fft.rfftfreq(S))[None, None, :]
    w = np.fft.irfft2(
        np.fft.rfft2(u) * ((1 - p - q) / (1 - p * fy - q * fy * fx)), s=(S, S)
    )
    t = np.roll(w, 1, axis=1)
    return np.stack(
        [
            u,
            np.tanh(2.5 * w) / 2.5,
            np.hypot(0.12, t) - 0.12,
            np.hypot(0.10, (w - t) * 0.5) - 0.10,
        ]
    )


def windows(fields):
    y = np.vstack([np.roll(fields.reshape(-1, S * S), i, axis=1) for i in range(WIDTH)])
    return y - y.mean(1, keepdims=True)


def kernel(y):
    # Six raster samples can depend on only eight samples of 35 modes.
    k = M * WIDTH - N * (WIDTH + TAPS - 1)
    spectrum, basis = eigh(y @ y.T / S**2, subset_by_index=[0, k])
    return basis[:, :k].T, spectrum[k - 1 :]


def remove_feedback(u):
    decay = np.full((2, M, 1, 1), 0.17)
    for step in range(28):
        f = lift(u, decay)
        y = windows(f)
        V, gap = kernel(y)
        if step == 27:
            break
        block = V.reshape(len(V), WIDTH, 4, M)
        parts = []
        for dp in np.eye(2) * 1e-5:
            # Hold the short annihilators fixed, differentiate the two memory terms.
            df = (lift(u, decay + dp[:, None, None, None]) - f) * 1e5
            dx = windows(df).reshape(WIDTH, 4, M, -1)
            parts.append(np.einsum("staj,tajp->jsp", block, dx, optimize="greedy"))
        J = np.vstack(parts).reshape(2 * M, -1)
        del parts
        dr = np.linalg.solve(J @ J.T, -J @ (V @ y).ravel())
        del J
        nxt = np.maximum(0.0, decay + 1.65 * dr.reshape(2, M, 1, 1))
        nxt /= np.maximum(1.0, nxt.sum(0) / 0.87)
        if np.max(np.abs(nxt - decay)) < 0.00015:
            break
        decay = nxt
    print("feedback steps and squared singular gap", step + 1, gap)
    assert gap[0] < 0.01 * gap[1]
    lines = V.reshape(-1, 4 * M)
    K = np.linalg.lstsq(lines[:, :M], lines[:, M:], rcond=None)[0]
    corrected = u + (K @ f[1:].reshape(3 * M, -1)).reshape(u.shape)
    return corrected - corrected.mean((1, 2), keepdims=True)


def recover_modes(folder, drive):
    V, gl = kernel(windows(drive))
    assert gl[0] < 0.01 * gl[1]
    # A valid three-tap impulse response is annihilated at every lag.
    rows = np.zeros((TAPS + WIDTH - 1, len(V), TAPS, M))
    for k in range(TAPS):
        rows[k : k + WIDTH, :, k] = V.reshape(-1, WIDTH, M).transpose(1, 0, 2)
    B = rows.reshape(-1, TAPS * M)
    s, vec = eigh(B.T @ B)
    print("bus impulse subspace gap", s[N - 1 : N + 1])
    assert s[N - 1] < 0.01 * s[N]
    taps = vec[:, :N].reshape(TAPS, M, N)
    H = np.fft.rfft(taps, n=S * S, axis=0)
    y = np.fft.rfft(drive.reshape(M, -1), axis=1).T[..., None]
    B = H.conj().transpose(0, 2, 1)
    freq = np.linalg.solve(B @ H, B @ y)
    latent = np.fft.irfft(freq[..., 0].T, n=S * S, axis=1)
    # A constant basis ambiguity cancels between the taps and the modes.
    bus = taps[:, :N, :].sum(0) @ latent
    q = unscramble(folder, bus)
    h = q.reshape(N, -1)
    vals, A = eigh(h @ h.T / S**2)
    return (A.T @ h / np.sqrt(vals[:, None])).reshape(q.shape)


def complement(plates, raw, offsets):
    # The recovered channels constrain the metric of the unknown mode basis.
    k = min(len(plates), 15)
    sample = np.stack(plates[:k])
    A = np.linalg.solve(raw @ raw.T, raw @ sample.T)
    G = A.T.reshape(k, len(offsets), N)
    diff = offsets[:, None] - offsets[None]
    shifts = [
        np.nonzero((diff == lag).all(-1))
        for lag in np.unique(diff.reshape(-1, 2), axis=0)
    ]
    lhs = np.empty((len(shifts), k, k, N, N))
    rhs = np.zeros((len(shifts), k, k))
    for j, (a, b) in enumerate(shifts):
        lhs[j] = np.einsum("imx,kmy->ikxy", G[:, a], G[:, b])
        if np.array_equal(a, b):
            rhs[j] = np.eye(k)
    L = lhs.reshape(-1, N * N)
    E = np.linalg.solve(L.T @ L, L.T @ rhs.ravel()).reshape(N, N)
    assert np.linalg.eigvalsh((E + E.T) / 2).min() > 0
    # Remaining rows must be orthogonal to all shifts of known rows.
    V = G @ E
    R = np.zeros((len(shifts), k, len(offsets), N))
    for j, (a, b) in enumerate(shifts):
        R[j][:, b] = V[:, a]
    R = R.reshape(-1, raw.shape[0])
    vals, vec = eigh(R.T @ R)
    return vec[:, vals < 1e-5]


def separate(q):
    offsets = np.asarray(list(product(range(4), repeat=2)))
    raw = np.vstack(
        [np.roll(q, (-i - j, -j), axis=(1, 2)).reshape(N, -1) for i, j in offsets]
    )
    w = np.array([math.comb(3, i) * math.comb(3, j) for i, j in offsets])
    weight = (w / w.max()).repeat(N) ** 0.46
    rng = np.random.default_rng(142417)
    accepted = {}
    prev = 0
    projection = np.eye(len(raw))
    cov = raw @ raw.T / S**2
    for iteration in range(14):
        Y = projection.T @ raw
        vals, B = eigh(Y @ Y.T / S**2)
        F = (B.T @ Y) / np.sqrt(vals[:, None])
        U = rng.normal(size=(384, len(F)))
        U /= np.linalg.norm(U, axis=1, keepdims=True)
        focus = B.T @ (B * weight[:, None]) if len(F) == len(raw) else None
        for step in range(38):
            a = U @ F
            deriv = (a < 0).mean(1, keepdims=True)
            g = deriv * U - (np.minimum(a, 0.0) @ F.T) / S**2
            if step < 25 and focus is not None:
                g = g @ focus
            U = g / np.linalg.norm(g, axis=1, keepdims=True)
        # Alternate integer projection and projection into the current window space.
        x = np.maximum(np.rint(U @ F * np.sqrt(MU) + MU), 0)
        for _ in range(14):
            v = (x @ F.T / S**2) @ F + MU
            nxt = np.maximum(np.rint(v), 0)
            if np.array_equal(nxt, x):
                break
            x = nxt
        candidates = x[x.sum(1) == 2500]
        if len(candidates):
            cand = np.unique(candidates, axis=0)
            reproject = np.linalg.solve(cov, (raw @ cand.T) / S**2).T @ raw + MU
            discrepancy = cand - reproject
            for r in cand[np.max(abs(discrepancy), axis=1) < 0.025]:
                a = r.astype(np.int64)
                accepted[a.tobytes()] = a
        print("independent count plates", iteration + 1, len(accepted))
        if len(accepted) >= N:
            break
        if len(accepted) >= 11 and (prev != len(accepted) or iteration % 3 == 0):
            ids = rng.permutation(len(accepted))
            plates = np.stack(list(accepted.values()))[ids]
            projection = complement(plates, raw, offsets)
            prev = len(accepted)
    assert len(accepted) == N
    ans = np.stack(list(accepted.values()))
    # Every recovered plate must lie in the window space, jointly.
    filters = np.linalg.solve(cov, (raw @ ans.T) / S**2)
    err = abs(filters.T @ raw + MU - ans)
    print("maximum pre-round count error", float(err.max()))
    assert err.max() < 0.025 and np.linalg.matrix_rank(filters) == N
    return ans.reshape(N, S, S)


def unmix(folder, images):
    assert images.shape == (M, S, S)
    return separate(recover_modes(folder, remove_feedback(images - 3.25)))
