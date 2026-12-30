"""Switched deflector downstream of unbalanced output couplers."""

import numpy as np


def steer(z, seed):
    rng = np.random.default_rng([seed, 3418])
    act = rng.choice(len(z), 48, replace=False)
    gain = np.array([1.13, 1.0, 0.76])
    z = z * gain
    n = z.shape[1]
    coords = np.moveaxis(np.indices((n, n)), 0, -1)

    def mixer():
        return np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))[0]

    h = np.diag(gain**2)
    for t in act:
        while True:
            left, right = mixer(), mixer()
            power = right @ h @ right.T.conj()
            wobble = np.linalg.norm(power[1:, 0])
            power[1:, 0] = 0
            power[0, 1:] = 0
            mean = left @ power @ left.T.conj()
            if wobble > 0.25 and np.linalg.norm(mean - h) > 0.41:
                break
        p = rng.integers(1, n, size=2)
        y = z[t] @ right.T
        y[..., 0] *= np.exp((2j * np.pi / n) * (coords @ p))
        z[t] = y @ left.T
    return z
