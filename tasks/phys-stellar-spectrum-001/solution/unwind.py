"""Joint unitary and nonlinear identification from the constant-amplitude constraints."""

import numpy as np

n = 6
ii, jj = np.triu_indices(n, 1)
basis = np.zeros((2 * len(ii), n, n), complex)
m = len(ii)
idx = np.arange(m)
basis[idx, ii, jj] = 1
basis[idx, jj, ii] = -1
basis[idx + m, ii, jj] = basis[idx + m, jj, ii] = 1j
delta = np.eye(n)[ii] - np.eye(n)[jj]
thermal = delta[:, :, None] * delta[:, None, :]


def memory(p, lag):
    f = np.exp(-2j * np.pi * np.fft.rfftfreq(p.shape[1]))[None, :, None]
    h = lag[:, None, None]
    H = f * (1 - h) / (1 - f * h)
    dH = f * (f - 1) / (1 - f * h) ** 2
    a = np.fft.rfft(p, axis=1)
    return np.fft.irfft(a * H, axis=1), np.fft.irfft(a * dH, axis=1)


def fit(z, d, verbose=False):
    b, t, k = z.shape
    p = abs(z) ** 2
    params = np.zeros((b, 2, m))
    lag = np.full(b, 0.43)
    I = np.eye(k)
    for step in range(10):
        w, dw = memory(p, lag)
        K = np.einsum("ijk,klm->ijlm", params, thermal)
        phase = p @ K[:, 0] + w @ K[:, 1]
        field = z * np.exp(-1j * phase)
        y = field @ d
        e = 0.5 * (1 - abs(y) ** 2)
        if verbose:
            print(
                "nonlinear step", step, np.max(abs(e)), np.std(e), lag.min(), lag.max()
            )
        # Right-invariant update of the unitary demixer.
        mat = np.einsum("bti,rij->btjr", y, basis)
        Jmix = (y.conj()[:, :, :, None] * mat).real
        # Derivatives with respect to symmetric differential phase matrices.
        sens = (
            field[:, :, None, :] * d.swapaxes(1, 2)[:, None] * y.conj()[:, :, :, None]
        ).imag
        terms = np.concatenate(
            [(p @ delta.T)[:, :, None, :], (w @ delta.T)[:, :, None, :]], axis=2
        )
        Jk = ((sens @ delta.T)[:, :, :, None, :] * terms[:, :, None]).reshape(
            b, t, n, 2 * m
        )
        Jlag = sens @ (dw @ K[:, 1])[:, :, :, None]
        J = np.concatenate([Jmix, Jk, Jlag], axis=3).reshape(b, t * n, -1)
        gram = J.transpose(0, 2, 1) @ J
        rhs = J.transpose(0, 2, 1) @ e.reshape(b, -1, 1)
        stepvec = np.linalg.solve(gram + 0.0001 * np.eye(4 * m + 1), rhs)[:, :, 0]
        H = np.einsum("ij,jkl->ikl", stepvec[:, : 2 * m], basis)
        d = d @ np.linalg.solve(I - 0.5 * H, I + 0.5 * H)
        params += stepvec[:, 2 * m : -1].reshape(b, 2, m)
        lag = np.clip(lag + np.clip(stepvec[:, -1], -0.20, 0.20), 0.18, 0.68)
    return field, d


def separate(z, d):
    fields = []
    modes = []
    for i in range(0, len(z), 52):
        f, c = fit(z[i : i + 52], d[i : i + 52], i == 0)
        fields.append(f)
        modes.append(c)
    r = np.concatenate(fields)
    q = np.concatenate(modes)
    v = abs(abs(r @ q) - 1).max(axis=(1, 2))
    print(
        "nonlinear residual quantiles",
        np.quantile(v, [0, 0.5, 0.8, 0.95, 0.99, 1]),
        (v > 0.01).sum(),
    )
    return r, q
