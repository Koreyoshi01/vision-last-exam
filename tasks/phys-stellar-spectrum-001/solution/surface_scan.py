"""Recover both deflector surfaces from a coherent translated scan."""

import itertools
from pathlib import Path

import numpy as np
from PIL import Image

H, W = 35, 67
N = H * W
T = 127


def refine(x, theta):
    # Jointly fit both wrapped phases and the port matrices. Eliminate
    # the two angular variables of each observation as a 2x2 block.
    m, n = x.shape[:2]
    lag = np.roll(x, 1, axis=1)
    unit = np.ones((m, n, 1))
    zero = np.zeros_like(unit)

    def product(u, v):
        return (u[:, :, :, None] * v[:, :, None, :]).reshape(m, n, 4)

    for iteration in range(7):
        z = np.stack([np.cos(theta), np.sin(theta)], -1)
        u, v = z[:, :, 0], z[:, :, 1]
        du, dv = -u[:, :, ::-1] * [1, -1], -v[:, :, ::-1] * [1, -1]
        zz = np.concatenate([zero, zero], 2)
        q = np.concatenate([unit, u, v, product(u, v), lag], 2)
        dq = np.stack(
            [
                np.concatenate([zero, du, zz, product(du, v)], 2),
                np.concatenate([zero, zz, dv, product(u, dv)], 2),
            ],
            axis=2,
        )
        qt = q.transpose(0, 2, 1)
        coef = np.linalg.solve(qt @ q, qt @ x)
        residual = x - q @ coef
        dz = dq @ coef[:, None, :9, :]
        if iteration == 6:
            return theta, np.max(abs(residual), axis=(1, 2))
        dt = dz.transpose(0, 1, 3, 2)
        pinv = np.linalg.solve(dz @ dt, dz)
        normal = np.eye(4) - dt @ pinv
        outer = (q[:, :, :, None] * q[:, :, None, :]).reshape(m, n, 169)
        lhs = (outer.transpose(0, 2, 1) @ normal.reshape(m, n, 16)).reshape(
            m, 13, 13, 4, 4
        )
        lhs = lhs.transpose(0, 1, 3, 2, 4).reshape(m, 52, 52)
        rhs = (qt @ (normal @ residual[:, :, :, None]).squeeze(-1)).reshape(m, 52, 1)
        dx = np.linalg.solve(lhs + np.eye(52) * 1.0e-6, rhs).reshape(m, 13, 4)
        theta += (pinv @ (residual - q @ dx)[:, :, :, None]).squeeze(-1)
    raise AssertionError


def fit(x, theta):
    result, errors = refine(x, theta.copy())
    rng = np.random.default_rng(4531)
    # Restart difficult fits with different local phases. Choose only by
    # the residuals of observed voltages.
    retry = np.flatnonzero(errors > 0.00015)
    print("Restarted port fits", len(retry), flush=True)
    for k in retry:
        a = theta[k] + rng.normal(size=(96, T + 1, 2)) * rng.uniform(
            0.03, 0.23, (96, 1, 1)
        )
        attempts, err = refine(np.repeat(x[k : k + 1], len(a), axis=0), a)
        j = err.argmin()
        if err[j] < errors[k]:
            result[k], errors[k] = attempts[j], err[j]
    print("Peak normalized port residual", errors.max(), flush=True)
    assert errors.max() < 0.00015
    return result


def recheck(images, steps):
    # With discrete relative phases fixed, refit all response coefficients.
    # The preceding four rounded samples contribute at most another
    # 0.072 count in one equation when the response coefficients are exact.
    phi = steps * (2 * np.pi / W)
    p, q = np.cos(phi), np.sin(phi)
    uv = np.concatenate([p, q], 2)
    cross = (uv[:, :, [0, 2], None] * uv[:, :, None, [1, 3]]).reshape(N, T + 1, 4)
    X = np.concatenate(
        [
            np.ones((N, T + 1, 1)),
            uv,
            cross,
            (np.roll(images, 1, axis=1) - 32768) / 10000,
        ],
        2,
    )
    XT = X.transpose(0, 2, 1)
    coef = np.linalg.solve(XT @ X, XT @ images)
    maximum = abs(X @ coef - images).max()
    print("Peak refit residual in counts", maximum, flush=True)
    assert maximum < 1.0
    for start, lo, hi in ((1, 7100, 13600), (5, 650, 1400), (9, 230, 720)):
        sv = np.linalg.svd(coef[:, start : start + 4], compute_uv=False)
        assert sv.min() > lo - 3 and sv.max() < hi + 3


def quadrature(folder):
    raw = np.asarray(Image.open(Path(folder) / "scan.png"), float)
    images = raw.reshape(16, H, 8, 4, W).transpose(1, 4, 0, 2, 3).reshape(N, T + 1, 4)
    x = (images - 32768) / 10000
    # Fit the affine images of two independent unit circles. Both have one
    # center. Use the full pencil to avoid singular basis choices.
    i, j = np.triu_indices(4)
    D = np.concatenate([x[:, :, i] * x[:, :, j], 2 * x, np.ones_like(x[:, :, :1])], 2)
    eig, v = np.linalg.eigh(D.transpose(0, 2, 1) @ D)
    ratio = (eig[:, 1] / eig[:, 2]).max()
    print("Largest quadrics ratio", ratio, flush=True)
    assert ratio < 0.7
    q = v[:, :, :2].transpose(0, 2, 1)
    Q = np.zeros((N, 2, 4, 4))
    Q[:, :, i, j] = q[:, :, :10] / np.where(i == j, 1, 2)
    Q[:, :, j, i] = Q[:, :, i, j]
    A = Q.reshape(N, 8, 4)
    B = A.transpose(0, 2, 1)
    center = np.linalg.solve(B @ A, -B @ q[:, :, 10:14].reshape(N, 8, 1))
    w = x - center.transpose(0, 2, 1)
    C = Q[:, 0] + 1j * Q[:, 1]
    poles = np.linalg.eigvals(np.linalg.solve(C, C.conj()))
    # Each doubled root gives a rank-two real combination of the forms.
    dots = (poles[:, 0, None] * poles.conj()).real
    order = np.argsort(dots, axis=1)
    groups = np.take_along_axis(poles, order, axis=1).reshape(N, 2, 2)
    theta = -np.angle(groups.mean(2)) / 2
    form = (
        np.cos(theta)[:, :, None, None] * Q[:, None, 1]
        - np.sin(theta)[:, :, None, None] * Q[:, None, 0]
    )
    form *= np.sign(np.trace(form, axis1=-2, axis2=-1))[:, :, None, None]
    val, vec = np.linalg.eigh(form)
    projection = w[:, None] @ (vec[:, :, :, 2:] * np.sqrt(val[:, :, None, 2:]))
    theta = np.arctan2(projection[:, :, :, 1], projection[:, :, :, 0]).transpose(
        0, 2, 1
    )
    phase = fit(x, theta).transpose(0, 2, 1) * W / (2 * np.pi)
    diff = phase - phase[:, :, :1]
    error = abs(diff - np.rint(diff)).max()
    print("Largest phase step residual", error, flush=True)
    assert error < 0.1
    steps = (np.rint(diff) % W).astype(np.int16).transpose(0, 2, 1)
    recheck(images, steps)
    return steps.transpose(1, 0, 2)


def signatures(rel):
    # Sorted unsigned phase differences remove independent pair swaps and
    # sign choices at each sensor site. A translation permutes the sites.
    labels = np.zeros((T, T), int)
    groups = {}
    for i in range(T - 1):
        delta = np.abs(rel[i + 1 : T] - rel[i])
        u, v = np.sort(np.minimum(delta, W - delta), axis=2).transpose(2, 0, 1)
        for j, z in enumerate(34 * u + v, i + 1):
            key = np.bincount(z, minlength=34 * 34).astype(np.int16).tobytes()
            label = groups.setdefault(key, len(groups) + 1)
            labels[i, j] = labels[j, i] = label
    return labels


def tag(d):
    a = np.abs(d)
    u, v = np.sort(np.minimum(a, W - a), axis=2).transpose(2, 0, 1)
    return 34 * u + v


def neighbor(rel, labels, step):
    a, b = np.where(labels == labels[0, step])
    good = (labels[0, a] == labels[step, b]) & (a != 0) & (a != step) & (b != step)
    a, b = a[good], b[good]
    left = tag(rel[a])
    right = tag(rel[b] - rel[step])
    table = {row.tobytes(): i for i, row in enumerate(left.T)}
    assert len(table) == N
    n = np.array([table[row.tobytes()] for row in right.T])
    assert len(np.unique(n)) == N
    # Multiplying the local frames by a signed permutation aligns the
    # relative coordinates on all shared samples.
    target = (rel[b] - rel[step]) % W
    src = rel[a][:, n]
    score = np.zeros(N, int)
    connection = np.zeros((N, 2, 2), np.int16)
    for mat in GROUP:
        good = ((src @ mat % W) == target).all((0, 2))
        score += good
        connection[good] = mat
    print(
        "Redundant edges",
        step,
        len(a),
        "unique signed frames",
        sum(score == 1),
        flush=True,
    )
    assert (score == 1).all()
    return n, connection


GROUP = np.array(
    [np.diag([u, v])[::t] for u, v, t in itertools.product([1, -1], repeat=3)], np.int16
)


def orbit(rel, labels):
    # One shift that visits the whole rectangular panel suffices.
    freq = np.bincount(labels.ravel())
    for step in np.argsort(-freq[labels[0]]):
        if step == 0:
            continue
        n, rot = neighbor(rel, labels, step)
        order = [0]
        while n[order[-1]] != 0:
            order.append(n[order[-1]])
        if len(order) == N:
            break
    else:
        raise AssertionError("No full orbit")
    frame = np.zeros((N, 2, 2), np.int16)
    frame[0] = np.eye(2, dtype=np.int16)
    field = np.zeros((N, 2), np.int16)
    for i in order:
        j = n[i]
        f = rot[i] @ frame[i]
        v = (field[i] + rel[step, i] @ frame[i]) % W
        if j == 0:
            assert np.array_equal(f, frame[j]) and np.array_equal(v, field[j])
        else:
            frame[j], field[j] = f, v
    relative = (field + (rel[:, :, None, :] @ frame).squeeze(2)) % W
    return relative[:, order]


def layout(cal):
    # Match the chirps for every possible origin, generator, axis order and
    # sign. The first two readings determine candidate locations of the
    # first two points of the orbit, which fix the entire progression.
    dims = np.array([H, W])
    coords = np.indices((H, W)).reshape(2, -1).T

    def bench(points):
        r, c = points.T
        return np.stack([r * r + c + 2 * r * c, r + c * c + 3 * r * c], 1) % W

    ref = bench(coords)
    result = []
    for rot in GROUP:
        target = cal @ rot % W
        change = (target[1] - target[0]) % W
        trial = (ref + change) % W
        key = lambda v: v[:, 0] * W + v[:, 1]
        i, j = np.nonzero(key(trial)[:, None] == key(ref)[None, :])
        origin = coords[i]
        stride = (coords[j] - origin) % dims
        bias = (ref[i] - target[0]) % W
        keep = (np.gcd(stride, dims) == 1).all(1)
        for k in (2, 3, 4, 20, 52):
            keep &= (bench((origin + k * stride) % dims) == (target[k] + bias) % W).all(
                1
            )
        for index in np.flatnonzero(keep):
            points = (origin[index] + np.arange(N)[:, None] * stride[index]) % dims
            if np.array_equal(bench(points), (target + bias[index]) % W):
                result.append(
                    (rot, bias[index], np.argsort(points[:, 0] * W + points[:, 1]))
                )
    ((rot, bias, layout),) = result
    return rot, bias, layout


def assemble(rel):
    labels = signatures(rel)
    assert labels.max() == (N - 1) // 2
    series = orbit(rel, labels)
    rot, bias, layout_idx = layout(series[-1])
    scans = ((series[:T, layout_idx] @ rot + bias) % W).reshape(T, H, W, 2)
    # Verify every sample of every scan and the distinct stage settings.
    source = scans[0]
    coords = []
    for im in scans:
        possible = np.argwhere((source == im[0, 0]).all(2))
        ((a, b),) = [
            (a, b)
            for a, b in possible
            if np.array_equal(im, np.roll(source, (-a, -b), (0, 1)))
        ]
        coords.append((a, b))
    assert len(set(coords)) == T and coords[0] == (0, 0)
    return source.astype(np.int64)


def surface(folder):
    return assemble(quadrature(folder))
