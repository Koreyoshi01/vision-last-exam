"""Synthetic light-addressed phase plate and a three-beam Fourier shear camera."""

import numpy as np
from PIL import Image

N = 71
K = 16
SUB = 67
R, C = np.indices((N, N))
TURN = 2j * np.pi / N


def combiner(rng):
    # Optical design condition, independent of the scene
    while True:
        a = rng.normal(size=(K, 3)) + 1j * rng.normal(size=(K, 3))
        a /= np.linalg.norm(a, axis=1, keepdims=True)
        corr = a[:, :, None] * a[:, None, :].conj()
        if np.linalg.cond(corr.reshape(K, 9)) < 4.5:
            return a


def pilot():
    return np.exp(TURN * np.array([0 * R, R, C, 7 * R * R + 3 * R * C + 11 * C * C]))


def heating():
    y, x = np.indices((SUB, SUB))
    pulses = np.array(
        [
            [13, 24],
            [23, 8],
            [7, 28],
            [21, -14],
            [29, 26],
            [16, -7],
            [11, 29],
            [27, 19],
            [17, -21],
            [3, 14],
            [22, 7],
            [30, -23],
            [18, 13],
            [9, -5],
            [32, -4],
            [26, 33],
        ]
    )
    return np.array(
        [
            5.8
            + 5.6 * np.cos(2 * np.pi * (a * y + b * x + (11.3 * t + 6.21 * t**2)) / SUB)
            for t, (a, b) in enumerate(pulses)
        ]
    )


def thermal(images, seed):
    rng = np.random.default_rng([seed, 4015])
    shape = (SUB, SUB)
    a, b, c = (
        rng.uniform(1, 1.25, shape),
        rng.uniform(0.12, 0.3, shape),
        rng.uniform(0.004, 0.018, shape),
    )
    right, down = rng.uniform(0.035, 0.115, (2, SUB, SUB))
    right[:, -1] = 0
    down[-1, :] = 0
    w = [
        (right, -1, 1),
        (np.roll(right, 1, axis=1), 1, 1),
        (down, -1, 0),
        (np.roll(down, 1, axis=0), 1, 0),
    ]
    # Pairwise thermal islands on the common backplane.
    edges = rng.permutation(SUB * SUB - 1).reshape(-1, 2)
    pair = np.arange(SUB * SUB)
    pair[edges] = edges[:, ::-1]
    loss = np.zeros_like(pair, float)
    loss[edges] = rng.uniform(0.10, 0.18, (len(edges), 1))
    lag = np.zeros_like(loss)
    lag[edges] = rng.choice([0.21, 0.37, 0.54, 0.68], (len(edges), 1))
    lag, loss = lag.reshape(shape), loss.reshape(shape)
    plate = np.zeros(shape)
    diag = a + b + loss + sum(v for v, _, _ in w)
    last = np.zeros(shape)
    states = []

    def sink(temperature):
        return lag * plate + 0.5 * (1 - lag) * (
            temperature + temperature.ravel()[pair].reshape(shape)
        )

    for source in np.concatenate([heating(), images]):
        u = last.copy()
        for _ in range(31):
            rhs = (
                source
                + b * last
                + loss * sink(u)
                + sum(v * np.roll(u, k, axis=j) for v, k, j in w)
            )
            u = 2 * rhs / (diag + np.sqrt(diag**2 + 4 * c * rhs))
        plate = sink(u)
        residual = (
            diag * u
            + c * u**2
            - source
            - b * last
            - loss * plate
            - sum(v * np.roll(u, k, axis=j) for v, k, j in w)
        )
        assert abs(residual).max() < 1e-10
        states.append(u)
        last = u
    return np.array(states)


def wavefront(images, seed):
    from taper import guide

    a = thermal(images, seed)
    from orders import cycle

    inp = guide(cycle(a, seed), seed)
    return np.concatenate(
        [pilot(), np.pad(inp, ((0, 0), (2, 2), (2, 2)), constant_values=1.0)]
    )


def patterns(x, seed):
    rng = np.random.default_rng(seed)
    source, pupil = np.exp(2j * np.pi * rng.random((2, N, N)))
    spectrum = np.fft.fft2(x * source, norm="ortho") * pupil
    while True:
        delta = rng.integers(N, size=(2, 2))
        if int(np.rint(np.linalg.det(delta))) % N:
            break
    gamma = rng.integers(N, size=(2, 2))
    out = [spectrum]
    for (v, u), (s, t) in zip(delta, gamma):
        out.append(
            np.roll(spectrum, (-v, -u), axis=(1, 2)) * np.exp(TURN * (s * R + t * C))
        )
    mix = combiner(rng)
    from steering import steer
    from switch import cascade

    field = steer(cascade(np.stack(out, axis=-1), seed), seed) @ mix.T
    # Each pair of detector ports shares a two-line AC amplifier.
    intens = abs(field) ** 2
    # Three orthogonal line-transfer stages with independent cyclic offsets.
    offsets = rng.integers(N, size=(3, N))
    yy = (R + offsets[0, C]) % N
    xx = (C + offsets[1, yy]) % N
    yy = (yy + offsets[2, xx]) % N
    intens = intens[:, yy, xx]
    centered = (intens - intens.mean(0)).reshape(len(x), N, N, 8, 2)
    g = rng.uniform(0.74, 1.26, (N, N, 8, 2))
    a = rng.uniform(-0.24, 0.24, (N, N, 8, 2))
    out = centered * g + centered[..., ::-1] * a
    out = out.reshape(len(x), N, N, 16)
    from bridge import receive

    out = receive(out, seed)
    data = np.rint(32768 + 7120 * np.arcsinh(1.45 * out))
    assert data.min() >= 0
    assert data.max() <= 65535
    return data.astype(np.uint16)


def expose(folder, images, seed):
    assert images.shape == (56, SUB, SUB)
    detector = patterns(wavefront(images, seed), seed)
    assert len(detector) == 152
    for j in range(19):
        block = detector[8 * j : 8 * j + 8]
        mosaic = block.transpose(0, 1, 3, 2).reshape(8 * N, K * N)
        Image.fromarray(mosaic).save(folder / f"camera_{j:02d}.png")
