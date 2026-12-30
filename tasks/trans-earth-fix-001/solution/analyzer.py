"""Registration and calibration of the cyclic three-step analyzer."""

from functools import lru_cache

import numpy as np

N = 240
LANES = 5


from banks import capture


@lru_cache(maxsize=2)
def reclock(root):
    """Align the early and late phase panels with the central scan clock."""
    paths = sorted(root.glob("lamp_*.png"))
    assert len(paths) == 16
    data = np.stack([capture(p) for p in paths])
    n, r = len(paths), N // LANES
    indices = np.arange(r)
    options = (
        (
            np.arange(N)[:, None, None]
            + np.array([-LANES, LANES])[None, :, None] * indices
        )
        % N
    ).reshape(-1, r)

    def waveform(t):
        z = data[:, :, :, t].reshape(n, N, r, LANES)
        z = z - z.mean(2, keepdims=True)
        z /= np.linalg.norm(z, axis=2, keepdims=True)
        return z.reshape(n, N, N)

    base = waveform(1)
    alltimes = []
    for col in [0, 2]:
        raw = waveform(col)
        out = np.empty((N, N), int)
        scores = []
        for lane in range(LANES):
            z = base[:, :, lane::LANES]
            a = np.fft.rfft(z)
            lag = np.stack([raw[:, :, i::LANES] for i in range(LANES)], axis=-2)
            f = np.fft.rfft(lag)
            x = np.fft.irfft(a[:, :, None].conj() * f)
            y = np.fft.irfft(a[:, :, None] * f)
            candidates = (
                np.stack([y, x], axis=-1).transpose(0, 1, 3, 2, 4).reshape(n, N, -1)
            )
            # Compare all five lanes at all cyclic shifts in both senses.
            # The background is common to all three steps.
            vote = candidates.sum(axis=0)
            pair = np.partition(-vote, 1, axis=1)[:, :2]
            scores.append(pair[:, 1] - pair[:, 0])
            out[:, lane::LANES] = options[vote.argmax(1)]
        assert np.min(scores) > 0.1 and np.all(np.sort(out) == np.arange(N))
        alltimes.append(out)
    return np.array(alltimes)


def frame(path):
    p = capture(path)
    cm, cp = reclock(path.parent)
    p[:, :, 0] = np.take_along_axis(p[:, :, 0], cm, axis=1)
    p[:, :, 2] = np.take_along_axis(p[:, :, 2], cp, axis=1)
    return p


def feature(p):
    """Use the ellipse-normalized contrast radius only for registration."""
    a, b, c = p.transpose(2, 0, 1)
    data = np.stack([b - (a + c) / 2, (a - c) / 2], axis=-1)
    gram = data.transpose(0, 2, 1) @ data / N
    d = ((data @ np.linalg.inv(gram)) * data).sum(2)
    return d**0.5


def vote(features):
    """For each cell and each possible partner row, find the nearest radius vector."""
    x = np.ascontiguousarray(features.reshape(N * N, -1), dtype="f")
    norm2 = np.sum(x * x, axis=1)
    score = np.empty((N * N, N), "f")
    for a in range(0, len(x), 2 * N):
        b = a + 2 * N
        dist = x[a:b] @ x.T
        dist *= -2
        dist += norm2
        dist += norm2[a:b, None]
        good = dist.reshape(b - a, N, N).min(axis=2)
        score[a:b] = good
    return score.reshape(N, N, N)


@lru_cache(maxsize=2)
def registration(root):
    """Return physical port number as a function of row and scan position."""
    features = np.stack(
        [feature(frame(path)) for path in sorted(root.glob("lamp_*.png"))], axis=2
    )
    scores = vote(features)
    L = N // LANES
    starts = np.arange(N)
    strides = LANES * np.flatnonzero(np.gcd(np.arange(L), L) == 1)
    j = np.arange(L)
    choices = ((starts[:, None, None] + strides[None, :, None] * j) % N).reshape(-1, L)
    out = np.empty((N, N), int)
    wins = []
    for i in range(N):
        for g in range(LANES):
            err = scores[i, g::LANES][j, choices].sum(1)
            a, b = np.partition(err, 1)[:2]
            wins.append(b / a)
            out[i, g::LANES] = choices[err.argmin()]
    assert min(wins) > 1.1 and np.all(np.sort(out) == np.arange(N))
    return out


def design(p):
    """Columns for the ideal contrasts, two lag corrections and curvature."""
    a, b, c = p.transpose(2, 0, 1)
    uv = np.stack([b - (a + c) / 2, (a - c) / 2], axis=-1)
    d = p - np.roll(p, 1, axis=1)
    return np.concatenate((uv, d, p - np.roll(p, 5, axis=1), p * p), axis=-1)


def projections(matrix):
    """Find the reciprocal real field using implicit orthogonal projection."""
    from scipy.sparse.linalg import LinearOperator, eigsh

    rows = np.arange(N)
    dim = matrix.shape[-1]
    excluded = matrix.copy()
    excluded[rows, rows, :] = 0
    q, r = np.linalg.qr(excluded)
    tr = q.transpose(0, 2, 1)

    # Compress transposition to the direct sum of row spaces. Only a
    # symmetric field in this image can attain eigenvalue +1.
    def apply(z):
        data = (q @ z.reshape(N, dim, 1))[:, :, 0]
        return (tr @ data.T[:, :, None]).reshape(-1)

    op = LinearOperator((N * dim,) * 2, matvec=apply, dtype=float)
    vals, vec = eigsh(op, k=1, which="LA", tol=1e-10, v0=np.ones(N * dim))
    assert vals[0] > 0.999
    return np.linalg.solve(r, vec.reshape(N, dim, 1))[:, :, 0]


def raw(path, order):
    """Recover complex contrast before removing residual scan phase."""
    m = design(frame(path))
    m = np.take_along_axis(m, order[:, :, None], axis=1)
    # Squared visibility is a quadratic form on the 11 columns.
    # There is no mixed term between ideal quadratures.
    i, j = np.triu_indices(m.shape[-1])
    pick = (i != 0) | (j != 1)
    i, j = i[pick], j[pick]
    lifted = m[:, :, i] * m[:, :, j] * (1 + (i != j))
    coef = projections(lifted)
    coef *= 0.125**2 / np.mean(
        np.einsum("ij,ij->i", coef, lifted[np.arange(N), np.arange(N)])
    )
    gram = np.zeros((N, m.shape[-1], m.shape[-1]))
    gram[:, i, j] = gram[:, j, i] = coef
    # The first two coefficients point along the positive real and
    # positive imaginary axes. Recover the factor using those columns.
    assert gram[:, 0, 0].min() > 0 and gram[:, 1, 1].min() > 0
    c = gram[:, :, 0] / np.sqrt(gram[:, 0, 0, None]) + 1j * gram[:, :, 1] / np.sqrt(
        gram[:, 1, 1, None]
    )
    return np.einsum("ijk,ik->ij", m, c)


def unit(t):
    return t / np.maximum(np.abs(t), 1e-14)


def steps(order):
    return (order - np.diag(order)[:, None]) % N


def get_speeds(z, order):
    neutral = unit(z) * unit(np.diagonal(z, axis1=1, axis2=2)).conj()[:, :, None]
    q = unit((neutral * neutral.transpose(0, 2, 1)).sum(0))
    s = steps(order)
    # Compare relative phase products at opposite ports. Average over
    # all captures to reduce the changing mechanical wobble.
    ks = np.arange(-95, 96)
    # likelihood table for other end
    stride = 16
    K = N * stride
    bins = np.arange(K)
    t = np.arange(N)
    d = 2 * np.pi * bins / K
    v = np.exp((np.cos(d) - 1) / 0.144**2)
    table = np.zeros((N, K))
    for k in ks:
        table += v[(bins[None, :] - k * t[:, None] * stride) % K]
    table = np.log(table + 1e-6)
    phase = np.rint(np.angle(q) * K / (2 * np.pi)).astype(int)
    votes = np.array([table[s.T, (phase - k * s * stride) % K].sum(axis=1) for k in ks])
    best = ks[np.argmax(votes, axis=0)]
    # Refine by conditioning on all the other rows' current choices.
    # Score one carrier across all rows by summing partner phasors.
    a = 2 * np.pi * s / N
    carrier = np.exp(-2j * np.pi * ks[:, None] * np.arange(N) / N)
    ordered = s.argsort(axis=1)
    for _ in range(4):
        target = q * np.exp(-1j * (best[:, None] * a).T)
        # Every row of s is a permutation. Use the inverse to apply
        # the bank of candidate carriers in one matrix multiply.
        score = (carrier @ np.take_along_axis(target, ordered, axis=1).T).real
        best = ks[np.argmax(score, axis=0)]
    assert np.min(np.ptp(np.partition(score, -2, axis=0)[-2:], axis=0)) > 10
    return best


def correct(z, order, ks, path):
    """Fit residual scan motion and refine the complex reciprocal field."""
    angle = order * 2 * np.pi / N
    b = z * np.exp(-1j * ks[:, None] * angle)
    y = unit(b) * unit(np.diag(b)).conj()[:, None]
    cycle = np.angle(y * y.T)
    damp = (abs(z) ** 2 + abs(z.T) ** 2) / 2
    one = np.ones_like(angle)
    g = np.stack([one, np.cos(angle), np.sin(angle)], axis=2)
    f = g - g[np.arange(N), np.arange(N)][:, None]

    # Fit a constant, cosine and sine on each row. Each reciprocal
    # edge contributes the sum of the corresponding endpoint phases.
    def joint(a, res):
        left = np.einsum("ijk,ij,ijl->ikl", a, damp, a)
        rhs = np.einsum("ijk,ij,ij->ik", a, damp, res)
        block = (
            a[:, :, :, None]
            * a.transpose(1, 0, 2)[:, :, None, :]
            * damp[:, :, None, None]
        )
        block[np.arange(N), np.arange(N)] += left
        return np.linalg.solve(
            block.transpose(0, 2, 1, 3).reshape(3 * N, 3 * N), rhs.reshape(-1)
        ).reshape(N, 3)

    # phase at r set by self-pair
    correction = joint(f + np.array([1, 0, 0]), cycle)
    ph = (
        np.einsum("ijk,ik->ij", f + np.array([1, 0, 0]), correction)
        + np.angle(np.diag(b))[:, None]
    )
    c = b * np.exp(-1j * ph)
    m = design(frame(path))
    m = np.take_along_axis(m, order[:, :, None], axis=1)
    # Project small departures from reciprocity onto the tangent spaces
    # of the row models, holding the estimated phases fixed in the Jacobian.
    h = m * np.exp(-1j * (ph + ks[:, None] * angle))[:, :, None]
    cols = np.concatenate(
        (np.delete(h, 1, 2), 1j * h[:, :, 1:], -1j * c[:, :, None] * g), axis=2
    )
    jac = np.concatenate((cols.real, cols.imag), axis=1)
    tr = jac.transpose(0, 2, 1)
    inv = np.linalg.solve(tr @ jac, tr)
    for _ in range(6):
        d = c.conj().T - c
        np.fill_diagonal(d, 0.125 - np.diag(c))
        rhs = np.hstack([d.real, d.imag])[:, :, None]
        change = (jac @ (inv @ rhs))[:, :, 0]
        c += 0.86 * (change[:, :N] + 1j * change[:, N:])
    assert np.max(abs(c - c.conj().T)) < 0.001
    fitted = (c + c.conj().T) / 2
    np.fill_diagonal(fitted, 1)
    return fitted


@lru_cache(maxsize=2)
def analyze(root):
    paths = sorted(root.glob("lamp_*.png"))
    order = registration(root).argsort(axis=1)
    raw_fields = np.asarray([raw(path, order) for path in paths])
    carrier = get_speeds(raw_fields, order)
    return {
        path: correct(data, order, carrier, path)
        for data, path in zip(raw_fields, paths, strict=True)
    }


def plate(path):
    """Estimate one coherence matrix using the 16 public lamp scans."""
    return analyze(path.parent)[path]
