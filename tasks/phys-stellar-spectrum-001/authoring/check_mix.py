"""Check discrete hypotheses for the conditional identifiability result in MIX.md."""

import math
import sys
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

SIZE, TOTAL = 67**2, 2500


def determinant(A):
    """Integer determinant via fraction-free elimination."""
    B = A.tolist()
    last = sign = 1
    for i in range(len(B) - 1):
        if not B[i][i]:
            j = next((j for j in range(i + 1, len(B)) if B[j][i]), None)
            if j is None:
                return 0
            B[i], B[j] = B[j], B[i]
            sign = -sign
        row = B[i]
        for j in range(i + 1, len(B)):
            d = B[j]
            for k in range(i + 1, len(B)):
                d[k] = (row[i] * d[k] - d[i] * row[k]) // last
        last = row[i]
    return sign * B[-1][-1]


def exact_product(A, B):
    # All double inputs and all intermediate integer dot products are exact.
    # This bound covers any summation order.
    assert np.max(np.abs(A)) * np.max(np.abs(B).sum(axis=0)) < 2**52
    return A @ B


def precondition(X):
    """Certify independence of the centered rows using integer arithmetic."""
    assert X.dtype == np.float64 and np.array_equal(X, np.rint(X))
    scale = 2**40
    gram = exact_product(X, X.T) * SIZE - TOTAL**2
    # Multiplication and subtraction here fit because every nonnegative row
    # has total 2500 and 2500**2 * 4489 < 2**35.
    P = np.rint(np.linalg.inv(gram) * scale)
    error = exact_product(P, gram) - scale * np.eye(len(X))
    norm = int(np.abs(error).sum(axis=1).max())
    assert norm < scale
    return P, norm, scale


def certify(counts):
    assert counts.shape == (35, 67, 67)
    assert np.all(counts >= 0) and np.array_equal(counts, np.rint(counts))
    assert np.all(counts.sum((1, 2)) == TOTAL)
    X = counts.astype(np.float64).reshape(35, SIZE)
    shifts = np.vstack(
        [
            np.roll(counts, (i + j, j), (1, 2)).reshape(35, SIZE)
            for i, j in product(range(-3, 4), repeat=2)
        ]
    ).astype(np.float64)
    _, delta, d = precondition(shifts)
    print("Independent centered shifts", len(shifts), "inverse residual", delta / d)

    rng = np.random.default_rng(2648239)
    gcd = 0
    for i in range(200):
        columns = rng.choice(SIZE, 36, replace=False)
        minor = (X[:, columns[1:]] - X[:, columns[0], None]).astype(np.int64)
        gcd = math.gcd(gcd, determinant(minor))
        if gcd == 1:
            break
    assert gcd == 1
    print("GCD of", i + 1, "difference minors", gcd)

    P, e, d = precondition(X)
    Z = exact_product(P, SIZE * X - TOTAL)
    # Shift a few large negative coefficients to other columns by refining
    # a clipped, row-centered candidate right inverse.
    h = 2**24
    Z0 = np.rint(np.maximum(Z / d, -0.75 / TOTAL) * h)
    A = int(
        abs(h * SIZE * np.eye(len(X)) - exact_product(Z0, (SIZE * X - TOTAL).T))
        .sum(axis=1)
        .max()
    )
    Zc = SIZE * Z0 - Z0.sum(axis=1, keepdims=True)
    radius = A * int(abs(Z).max())
    den = (d - e) * h * SIZE
    lower = TOTAL * (int(Zc.min()) * (d - e) - radius)
    upper = TOTAL * (int(Zc.max()) * (d - e) + radius)
    print("Bounds on integer coefficients", lower / den, upper / den)
    assert lower > -den and upper < 12 * den
    assert math.gcd(SIZE, TOTAL) == 1 and 35 * 11 < SIZE


def verify_detector(folder):
    """Check the local rank of normalized gain constraints at the fitted data."""
    from axis_modes import correct
    from PIL import Image

    obs = np.concatenate(
        [
            np.asarray(Image.open(folder / f"axis_{h}.png"), float).reshape(27, 67, 67)
            for h in range(2)
        ]
    )
    blocks = correct((obs / 120000) ** 2)
    norm = np.sqrt(np.sum(blocks**2, axis=0))
    i, j = np.triu_indices(67, 1)
    gram = np.zeros((len(i), len(i)))
    equations = 0
    for D in blocks:
        values, basis = np.linalg.eigh(D)
        null = basis[:, values < 1e-5]
        a, b = np.triu_indices(null.shape[1])
        # Linearize the upper triangle of null.T @ delta(D) @ null.
        L, R = null[i], null[j]
        J = L[:, a] * R[:, b] + L[:, b] * R[:, a]
        J *= (D[i, j] / norm[i, j])[:, None]
        gram += J @ J.T
        equations += len(a)
    s = np.sqrt(np.linalg.eigvalsh(gram))
    print("Normalized gain Jacobian", equations, "by", len(i), "extrema", s[0], s[-1])
    assert equations == 14412 and s[0] > 0.08 and s[-1] < 0.7


def check_monitor(folder, seed=778132):
    """Solve the sparse sweeps, then compare against the full bank record."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "solution"))
    from axis_modes import axes
    from plate_monitor import combine, complete, read

    verify_detector(folder)
    observed_axes = axes(folder)
    samples, F = combine(read(folder))
    observed = complete(samples)
    from axis_bench import bench
    from exposure_mix import mode_settings

    actual_axes = bench(None, seed)
    actual_axes *= np.sign(np.sum(observed_axes * actual_axes, axis=1, keepdims=True))
    deviation = np.max(abs(observed_axes - actual_axes))
    print("Worst axis element discrepancy", deviation)
    assert deviation < 0.0001

    rng = np.random.default_rng(seed)
    rng.normal(size=(6, 35, 35))
    L, V, W, Z, _, M = mode_settings(rng)
    a, b, c, d = observed
    # F M is the common basis. Report its error and use its polar factor.
    h, e, v = np.linalg.svd(F @ M)
    O = h @ v
    error = np.max(abs(e - 1))
    assert error < 0.002
    residuals = []
    for i in range(67):
        pred = a[i] @ b @ c[i] @ d
        truth = O @ L[i] @ V @ W[i] @ Z @ O.T
        residuals.extend(np.linalg.norm(pred - truth, axis=(-1, -2)) / np.sqrt(35))
    worst = max(residuals)
    print(
        "Pupil scale error",
        error,
        "maximum relative error over",
        len(residuals),
        "mode transfers",
        worst,
    )
    assert len(residuals) == 4489 and worst < 0.004


def check():
    from exposure_mix import mix

    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "solution"))
    from invert_mix import unmix

    def unordered(plates):
        return sorted(a.astype(np.int64).tobytes() for a in plates)

    rng = np.random.default_rng(840134)
    pixels = rng.integers(0, SIZE, (35, TOTAL))
    counts = np.stack([np.bincount(x, minlength=SIZE) for x in pixels]).reshape(
        35, 67, 67
    )
    certify(counts)
    for seed in (778132, 196631):
        with TemporaryDirectory() as temp:
            folder = Path(temp)
            images = mix(folder, counts, seed)
            y = images + rng.uniform(-0.0002, 0.0002, size=images.shape)
            recovered = unmix(folder, y)
            check_monitor(folder, seed)
        assert unordered(counts) == unordered(recovered)
        print("Matched all 35 count plates, instrument", seed)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        for path in sys.argv[1:]:
            certify(np.load(path))
    else:
        check()
