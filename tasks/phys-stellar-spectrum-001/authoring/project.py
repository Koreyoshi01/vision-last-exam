"""Draw the independent source record first, then expose the five orders."""

import deflectors
import numpy as np

P = 67
N = 2500
TIMES = (-13, -8, -1, 0, 3, 7, 14)
DISP = [[1, -3], [-2, -4], [3, 1], [-3, 2], [2, 5]]
SEED = 817349129
MOUNT = 568114


def sky(seed=SEED):
    # Define the origin by subtracting the centroid on the periodic grid.
    rng = np.random.default_rng(seed)
    s = rng.integers(0, P, (N, 8))
    a = (s - s.sum(0) * pow(N, -1, P)) % P
    assert np.all(a.sum(0) % P == 0)
    assert np.unique(a, axis=0).shape[0] == N
    return a


def project(catalog, seed=MOUNT, ticks=TIMES):
    rng = np.random.default_rng(seed)

    times = np.array(ticks)
    assert len(set(times)) == 7 and sorted(times) == list(times)
    assert tuple(times[[2, 3, 6]]) == (-1, 0, 14) and times[0] >= -15
    while True:
        scale = (1 + rng.integers(P) * times + rng.integers(P) * times**2) % P
        if scale.all():
            break
    walk = rng.integers(P, size=(7, 2))
    walk[2:4] = 0
    lut = deflectors.maps(seed)
    pictures = []
    for i, t in enumerate(times):
        pos = catalog[:, :2] + t * catalog[:, 2:4] + t * t * catalog[:, 4:6]
        line = catalog[:, 6] + t * catalog[:, 7]
        pos = (pos + line[:, None] * walk[i]) * pow(int(scale[i]), -1, P)
        for order in DISP:
            center = pos + np.outer(line, order)
            while True:
                plate = rng.integers(-33, 34, (2, 2))
                if t == 0 and order == DISP[0]:
                    plate[0, 0] = 1
                if (plate[0, 0] * plate[1, 1] - plate[0, 1] * plate[1, 0]) % P:
                    break
            offset = rng.integers(P, size=2)
            x, y = ((center @ plate.T + offset) % P).T
            alpha = rng.integers(1, P)
            a, b = lut[len(pictures)].T
            x = (x + alpha * y * y + a[y]) % P
            y = (y + b[x]) % P
            pictures.append(np.bincount(x + P * y, minlength=P * P).reshape(P, P))
    return rng.permutation(pictures, axis=0)
