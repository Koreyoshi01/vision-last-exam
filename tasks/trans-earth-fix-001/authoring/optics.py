"""Pre-slicer scan followed by a clocked diffraction readout on sky exposures."""

import numpy as np

N = 1080.0
rate = 2 * np.pi / N


def split_and_scan(points, index, head):
    rng = np.random.default_rng([378110, index, head])
    center = points[rng.integers(len(points))]
    j = np.arange(6 + head)
    while True:
        freq = rng.choice(np.arange(3, 19), size=3, replace=False)
        h, *g = freq
        if h % 2 == 0:
            continue
        dx, dy = rng.uniform([51, 55], [112, 111])
        amp = rng.uniform([65.0, 31.0, 31.0], [125.0, 74.0, 74.0])
        tilt = rng.uniform(-np.pi, np.pi, 3)
        ratio = 2 * np.cos(h * rate * dy)
        angle = h * rate * dy * j + tilt[0]
        x = j * dx + amp[0] * np.sin(angle)
        curve = np.diff(x, 2)
        a = np.outer(x, g) * rate
        design = np.column_stack([np.ones(len(j)), j, np.sin(a), np.cos(a)])
        if (
            0.21 < abs(ratio) < 1.57
            and np.min(abs(curve)) > 25
            and np.linalg.svd(design[:6], compute_uv=False)[-1] > 0.22
        ):
            break
    combined = np.vstack([points, center + j[1:, None] * [dx, dy]])
    x, y = combined.T
    X = x + amp[0] * np.sin(h * rate * y + tilt[0] - h * rate * center[1])
    Y = y + np.sin(np.outer(X - center[0], g) * rate + tilt[1:]) @ amp[1:]
    # Two periodic deflectors, one in the second diffraction order.
    slopes = [
        (p, q)
        for p in range(4, 13)
        for q in range(-12, 13)
        if abs(q) > 3 and np.gcd(p, q) == 1
    ]
    plate = np.random.default_rng([274183, index])
    p, q = slopes[plate.integers(len(slopes))]
    offsets = [
        (r, s) for r in range(-18, 19) for s in range(-18, 19) if p * s - q * r == 1
    ]
    r, s = offsets[rng.integers(len(offsets))]
    return np.column_stack([s * X - q * 2 * Y, -r * X + p * 2 * Y])


def project_pair(centers, pilot, index, head, A, k, m):
    motor = np.random.default_rng([9306481, index, head])
    orders = motor.choice(np.arange(7, 21), size=4, replace=False)
    depth = motor.uniform(0.00078, 0.00138, size=4)
    phase = motor.uniform(0, 2 * np.pi, size=4)
    coupling = motor.uniform(1.10, 1.95)

    def project(rays):
        x, y = rays.T
        angle = 2 * np.pi / 0.118 * np.outer(x, orders) + phase
        v = y + x * x * (k + m * x) + np.sin(angle) @ depth
        u = x + coupling * v * v + 0.028 * (np.floor(v / 0.0105) % 2)
        return np.column_stack([u, v]) @ (0.27 * A).T

    return split_and_scan(project(centers), index, head), project(pilot)


def retime(field, setting):
    """One circulating phase scanner shared by a cal/sky exposure pair."""
    horizontal, sign, k, l = setting
    t, v = field[:, ::horizontal].T
    t = (t + sign * v) % N
    perm = np.argsort(t)
    t = t[perm]
    v = v[perm] % N
    diff = rate * (np.roll(v, -k) - v)
    # One arm takes the delayed transverse beat. The other drives a
    # fractional delay through an integrating shutter.
    vv = v + (0.31 / rate) * np.sin(diff)
    forward = np.cos(rate * (np.roll(vv, -1) - np.roll(vv, 1))) > 0
    meeting = forward & ~np.roll(forward, -1)
    alpha = np.where(meeting | np.roll(meeting, 1), 0.709, 0.303)
    alpha += 0.158 * np.cos(diff + np.roll(diff, -l))
    gaps = (np.roll(t, -1) - t) % N
    tt = t + alpha * np.where(forward, gaps, -np.roll(gaps, 1))
    out = np.empty_like(field)
    out[perm] = np.column_stack([tt - sign * vv, vv])[:, ::horizontal]
    return out


def scanner(index):
    # Instrument settings selected for stability under small phase errors.
    presets = (
        (1, -1, -1, 7),
        (1, 1, 5, 3),
        (-1, -1, -1, 7),
        (-1, -1, 3, 4),
        (1, 1, -1, 4),
        (-1, -1, 3, 4),
        (1, -1, 4, 3),
        (1, -1, 5, 3),
    )
    return presets[index - 1]
