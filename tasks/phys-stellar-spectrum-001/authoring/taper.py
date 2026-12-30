"""A coherent tapered fiber relay with unrecorded paths and probe gratings."""

import numpy as np


def markers(rng):
    n = 67
    y, x = np.indices((n, n))
    # Line directions resolved by the asymmetric sinusoidal plate.
    while True:
        a, b, c, d = rng.integers(n, size=4)
        det = (a * d - b * c) % n
        h = np.array([d, -c, d - c, 2 * d + c])
        if det and all(h % n) and len(set(np.r_[h, -h] % n)) == 8:
            break
    p, q = (a * y + b * x) % n, (c * y + d * x) % n
    mu, nu, delta = rng.integers(1, n, size=3)
    # Fractional carrier offsets are spread over both readouts to avoid
    # unresolved line aliases. Whole fringe offsets stay arbitrary.
    pairs = rng.choice(72, size=n, replace=False)
    row = np.stack([pairs // 9 / 8, pairs % 9 / 9])
    offset = (
        row + rng.uniform(-0.015, 0.015, row.shape) + rng.integers(n, size=row.shape)
    )
    z = 2 * np.pi / n
    chirps = [
        z * (mu * p * p + offset[0, q]),
        z * (nu * (p - delta) ** 2 + offset[1, q]),
    ]
    tag = (
        0.86 * np.sin(z * y)
        + 0.50 * np.cos(z * x)
        + 0.29 * np.sin(z * (y + x))
        + 0.14 * np.sin(z * (2 * y - x))
    )
    return np.exp(1j * np.stack([np.zeros((n, n)), *chirps, tag]))


def guide(signals, seed):
    rng = np.random.default_rng([seed, 339451])
    signals = np.concatenate([markers(rng), signals], axis=0)
    m = len(signals)
    vectors = signals.reshape(m, -1)[:, rng.permutation(67 * 67)]
    bundles = vectors[:, :-1].reshape(m, 748, 6)
    a = rng.normal(size=(748, 6, 6)) + 1j * rng.normal(size=(748, 6, 6))
    q = np.linalg.qr(a)[0]
    gain = rng.uniform(0.73, 1.14, (748, 6, 1))
    out = np.einsum("fji,afi->afj", q, bundles)
    from power_phase import thermal_fibres

    out = thermal_fibres(out, seed) * gain[:, :, 0][None]
    ports = out.reshape(m, 187, 24)
    locations = rng.random((187, 24)).argsort(axis=1)
    ports = ports[:, np.arange(187)[:, None], locations]
    return np.concatenate([ports.reshape(m, -1), vectors[:, -1:]], axis=1).reshape(
        signals.shape
    )
