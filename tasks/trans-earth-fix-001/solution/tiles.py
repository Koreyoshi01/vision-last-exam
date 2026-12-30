"""Estimate the complex signal, image response and receiver phases jointly."""

import numpy as np


def adj(a):
    return a.conj().swapaxes(-1, -2)


def polar(a):
    u, _, v = np.linalg.svd(a)
    return u @ v


def dense(x):
    return x.reshape(20, 20, 12, 12, 2, 2).transpose(0, 2, 4, 1, 3, 5).reshape(480, 480)


def group(x):
    return (
        x.reshape(20, 12, 2, 20, 12, 2)
        .transpose(0, 3, 1, 4, 2, 5)
        .reshape(20, 20, 144, 4)
    )


def phase(z):
    return z / np.maximum(np.abs(z), 1e-12)


def synchronize(residual, saved):
    """Use the cross moment of residual and data, without conjugation."""
    n = 12
    a = (residual[:, :, :, None, :] * saved[:, :, :, :, None]).reshape(20, 20, n, n, 16)

    def dominant(q):
        q = q.reshape(20, n, -1)
        h = q @ adj(q)
        h[:, np.arange(n), np.arange(n)] = 0
        return phase(np.linalg.eigh(h).eigenvectors[:, :, -1])

    return dominant(a.transpose(0, 2, 1, 3, 4)), dominant(a.transpose(1, 3, 0, 2, 4))


def lock(q, r, c):
    """Update the two axes of the separable phase surface."""
    q = q.reshape(20, 20, 12, 12)
    for _ in range(2):
        r = phase((q @ c[None, :, :, None].conj()).sum(1)[..., 0])
        c = phase((r[:, None, None, :].conj() @ q).sum(0)[:, 0])
    return r, c


def ramp(r, c):
    return (r[:, None, :, None] * c[None, :, None, :]).reshape(20, 20, 144, 1)


def correct(m, cal, attempt=0):
    data = group(m)
    keep = m != 0
    if attempt:
        rng = np.random.default_rng(attempt)
        shape = (20, 20, 4, 4)
        p = polar(rng.normal(size=shape) + 1j * rng.normal(size=shape))
        data = data @ p

    def register(pred):
        nonlocal data
        left = polar(adj(data) @ group(pred))
        data = data @ left

    # Concentrate the spectrum using the gradient of the fourth
    # singular-value moment. Remove an empirical diagonal energy bias.
    f = dense(data)
    last = 0.0
    for iteration in range(65):
        s = f @ f.conj().T
        norm = np.linalg.norm(s)
        if iteration > 7 and 0 <= norm - last < 1e-7 * norm:
            break
        last = norm
        register(s @ f - 1.85 * (s.diagonal().real[:, None] * f))
        f = dense(data)
    # Search the likely rank range. Each of the 18 pilot rays occurs
    # once per head. Sky fields have at least 7 + 7 + 5 + 6 events.
    u, t, _v = np.linalg.svd(f, full_matrices=False)
    r = 36 if cal else 25 + (t[24:74] / t[25:75]).argmax()
    base = u[:, :r]
    e0 = np.inf
    saved = group(m)
    inverse = np.linalg.pinv(saved)
    for j in range(100):
        # Project into the rank-r signal space and update tile orientations.
        z = np.linalg.qr(f.T @ base.conj(), mode="reduced")[0]
        a = f @ z.conj()
        base = np.linalg.qr(a, mode="reduced")[0]
        prediction = a @ z.T
        target = group(prediction)
        # Begin with only the direct term. Its residual estimates
        # the conjugate term once the subspaces have stabilized.
        if j <= 10:
            p = inverse @ target
            data = saved @ p
            if j == 10:
                r1, c1 = synchronize(target - data, saved)
        else:
            q = ramp(r1, c1)
            design = np.concatenate([saved, saved.conj() * q], axis=-1)
            d = adj(design)
            p = np.linalg.solve(d @ design, d @ target)
            fixed = saved @ p[:, :, :4]
            twin = saved.conj() @ p[:, :, 4:]
            rr = ((target - fixed) * twin.conj()).sum(-1)
            r1, c1 = lock(rr, r1, c1)
            q = ramp(r1, c1)
            data = fixed + twin * q
        values = dense(data)
        delta = values - prediction * keep
        e = np.linalg.norm(delta) / 480
        if j > 12 and (e < 0.00035 or (j > 20 and e > 0.99999 * e0)):
            break
        f = prediction + 1.4 * delta
        e0 = e
    if e > 0.004:
        if attempt < 2:
            return correct(m, cal, attempt + 1)
        raise ValueError(("tile calibration residual", e, r))
    return values, (a, z), p, q


def render(pred, p, q):
    # The inverse map acts jointly on [M, phase * conj(M)].
    double = np.concatenate((p, p[:, :, np.r_[4:8, :4]].conj()), axis=-1)
    z = group(pred)
    return dense(
        (np.concatenate((z, q * z.conj()), axis=-1) @ np.linalg.inv(double))[..., :4]
    )
