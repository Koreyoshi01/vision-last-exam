"""Three-step interferograms of normalized coherence under cyclic charge transfer."""

from functools import lru_cache

import numpy as np

N = 240
LANES = 5


@lru_cache(maxsize=4)
def scanner(seed):
    rng = np.random.default_rng([423972, seed])
    w = N // LANES
    bank = rng.random((N, LANES)).argsort(axis=1)
    step = rng.choice(np.flatnonzero(np.gcd(np.arange(w), w) == 1), bank.shape)
    index = rng.integers(0, w, bank.shape)
    source = (index[:, None] + step[:, None] * np.arange(w)[None, :, None]) % w
    return (LANES * source + bank[:, None, :]).reshape(N, N)


@lru_cache(maxsize=4)
def clocks(seed):
    rng = np.random.default_rng([561975, seed])
    bank = rng.random((2, N, LANES)).argsort(axis=-1)
    direction = rng.choice([-1, 1], bank.shape)
    origin = rng.integers(0, N // LANES, bank.shape)
    u = np.arange(N // LANES)[None, None, :, None]
    return (
        (origin[:, :, None, :] + direction[:, :, None, :] * u) * LANES
        + bank[:, :, None, :]
    ).reshape(2, N, N) % N


def render(corr, seed, arm, k):
    z = corr.copy()
    np.fill_diagonal(z, 0.125)
    wiring = scanner(seed)
    z = np.take_along_axis(z, wiring, axis=1)
    sensor = np.random.default_rng([7338, seed, arm, k])
    bias = sensor.uniform(23600, 41936, (N, N))
    contrast = sensor.uniform(72000, 94000, (N, 1))
    speed = np.random.default_rng([37630, seed]).integers(-95, 96, (N, 1))
    phase = np.arange(N) * 2 * np.pi / N
    wobble = sensor.uniform(-0.325, 0.325, (N, 2))
    delay = (
        sensor.uniform(-np.pi, np.pi, (N, 1))
        + speed * phase
        + wobble @ np.stack([np.cos(phase), np.sin(phase)])
    )
    step = sensor.uniform(1.15, 1.65, (N, 1))
    triplet = []
    for t in [-1, 0, 1]:
        target = bias + contrast * (z * np.exp(1j * (delay + t * step))).real
        a = sensor.uniform(0.06, 0.25, (N, 1))
        b = sensor.uniform(0.04, 0.17, (N, 1))
        gain = sensor.uniform(-0.35, 0.35, (N, 1))
        q = target
        for _ in range(35):
            x = (
                target
                - 32768
                + a * np.roll(q - 32768, 1, axis=1)
                + b * np.roll(q - 32768, 5, axis=1)
            )
            q = 32768 + 2 * x / (
                1 + a + b + np.sqrt((1 + a + b) ** 2 + 4 * gain * x / 65536)
            )
        if t:
            q = np.take_along_axis(
                q, np.argsort(clocks(seed)[int(t > 0)], axis=1), axis=1
            )
        triplet.append(q)
    waves = np.stack(triplet).reshape(3, 30, 8, N) - 32768
    values = bank(seed) @ waves
    encoded = values.reshape(3, 30, 8, 48, 5).transpose(1, 0, 4, 2, 3)[
        :, :, :, :, None, :
    ]
    shifted = shuffle(cycle(encoded, late(seed)), slots(seed))
    values = shifted[:, :, :, :, 0].transpose(1, 0, 3, 4, 2).reshape(3, N, N)
    pixels = np.rint(np.hstack(values.reshape(3, N, N)) / 0.92 + 32768)
    assert pixels.max() < 65536 and pixels.min() >= 0
    return pixels.astype(np.uint16)


@lru_cache(maxsize=2)
def bank(seed):
    bits = np.arange(8)
    m = np.broadcast_to(np.eye(8), (3, 30, 8, 8)).copy()
    rng = np.random.default_rng([87963, seed])
    for t in range(3):
        i = bits[(bits & (1 << t)) == 0]
        j = i | (1 << t)
        angle = 0.67 * rng.choice([-1, 1], (3, 30, 4, 1))
        c, s = np.cos(angle), np.sin(angle)
        x, y = m[:, :, i], m[:, :, j]
        m[:, :, i], m[:, :, j] = x * c - y * s, x * s + y * c
    return m


def slots(seed):
    rng = np.random.default_rng([56171, seed])
    m = rng.random((30, 3, 8)).argsort(axis=0)
    m[:, :, 0] = np.arange(30)[:, None]
    return m


def shuffle(y, m):
    return np.take_along_axis(y, m[:, :, None, :, None, None], axis=0)


def late(seed):
    rng = np.random.default_rng([71453, seed])
    order = rng.random((30, 3, 8, 5)).argsort(axis=-1)
    sign = rng.choice([-1, 1], order.shape)
    idx = rng.integers(48, size=order.shape)
    phases = (sign[:, :, :, :, None] * np.arange(48) + idx[:, :, :, :, None]) % 48
    out = order[:, :, :, :, None] * 48 + phases
    out[:, :, 0] = np.arange(240).reshape(5, 48)
    return out.reshape(30, 3, 8, 240)


def cycle(data, ix):
    flat = data.transpose(0, 1, 3, 4, 2, 5).reshape(30, 3, 8, data.shape[4], 240)
    mod = np.take_along_axis(flat, ix[:, :, :, None, :], axis=-1)
    return mod.reshape(30, 3, 8, data.shape[4], 5, 48).transpose(0, 1, 4, 2, 3, 5)
