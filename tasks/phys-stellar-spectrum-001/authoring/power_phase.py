"""Balanced instantaneous and thermal optical phase coupling in the fiber taper."""

import numpy as np


def thermal_fibres(out, seed):
    rng = np.random.default_rng([seed, 2561])
    count, n = out.shape[1:]

    def coupling(limit):
        a = rng.uniform(-limit, limit, (count, n, n))
        a = (a + a.swapaxes(1, 2)) / 2
        proj = np.eye(n) - 1 / n
        return proj @ a @ proj

    hot = coupling(0.20)
    slow = coupling(0.26)
    lag = rng.uniform(0.18, 0.68, (count, 1))
    p = abs(out) ** 2
    result = np.empty_like(out)
    state = np.zeros((count, n))
    for val in p:
        state = (1 - lag) * val + lag * state
    state /= 1 - lag ** len(p)
    for i, val in enumerate(p):
        phase = np.einsum("ijk,ik->ij", hot, val) + np.einsum("ijk,ik->ij", slow, state)
        result[i] = out[i] * np.exp(1j * phase)
        state = (1 - lag) * val + lag * state
    return result
