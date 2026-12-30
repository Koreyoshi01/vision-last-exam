"""Construct a pair of sparse planar apertures with independent folded feeds."""

import numpy as np


def array_layout(seed=7416847):
    """Translated panels interconnect the two arms. Each also has one local fold."""
    rng = np.random.default_rng(seed)
    # A lateral feed offset is constrained to one axis. The transverse
    # phase centers are balanced on every port, even in the second bank.
    centers = np.array([[1862, 0], [-2470, 0], [1159, 0]])

    def taps(n):
        a, b = rng.integers(-57000, 57001, (2, n, 2))
        a[1::2, 1] = a[::2, 1]
        a[1::2, 0] += (a[::2, 0] - a[1::2, 0]) % 19
        s = np.zeros((n, 2), int)
        s[:, 0] = 19 * rng.integers(-380, 381, n)
        return np.stack([a, b, s - a - b], axis=1)

    def swap(panel):
        z = panel.copy()
        z[:, 0] = z[np.arange(len(z)) ^ 1, 0]
        return z

    panel = taps(36)
    out = []
    for arm in range(2):
        left = taps(18)
        right = centers[arm] - swap(left)
        shared = panel if arm == 0 else swap(panel) + centers[2]
        section = np.concatenate([left, right, shared, taps(8)])
        section = rng.permutation(section)
        section = section[
            np.arange(80)[:, None], rng.random((80, 3)).argsort(axis=1)
        ].reshape(-1, 2)
        assert np.unique(section, axis=0).shape == (240, 2)
        out.append(section)
    return np.array(out)


if __name__ == "__main__":
    a, b = array_layout()

    def counts(kind, z):
        vectors, n = np.unique(z.reshape(-1, 2), return_counts=True, axis=0)
        top = np.argsort(-n)
        print(kind, vectors[top[0]], n[top[:3]])

    for i, u in enumerate([a, b]):
        j, k = np.where(~np.eye(len(u), dtype=bool))
        counts(f"Arm {i} translations", u[j] - u[k])
        counts(f"Arm {i} reflections", u[:, None] + u)
    counts("Inter-arm translations", b - a[:, None])
    counts("Inter-arm reflections", b + a[:, None])

    sites = np.stack([a, b]).reshape(2, 80, 3, 2).sum(2)
    assert not np.any(sites[:, :, 1])
    dx = sites[:, :, 0] - sites[:, :1, 0]
    print("Projected period multiplier", np.gcd.reduce(dx.ravel()))
    assert np.gcd.reduce(dx.ravel()) == 19

    # Same-arm differences span the whole integer plane precisely when the
    # integer span is full rank and the gcd of all 2-by-2 minors is one.
    d = np.vstack([a - a[0], b - b[0]])
    minors = d[:, 0, None] * d[:, 1] - d[:, 1, None] * d[:, 0]
    print("GCD of minors", np.gcd.reduce(minors.ravel()))
    assert np.gcd.reduce(minors.ravel()) == 1
