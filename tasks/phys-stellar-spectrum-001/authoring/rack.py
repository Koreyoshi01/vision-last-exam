"""Geometric optical calibration of the two-axis mirror rack."""

from pathlib import Path

import numpy as np
from PIL import Image

H, W, P, T = 23, 67, 11, 180


def setup(seed):
    rng = np.random.default_rng([478912, seed])
    commands = rng.integers(-33, 34, (H, W, 2))

    def coupled(rng):
        a, b, c = rng.uniform([0.085, 0.085, -0.07], [0.285, 0.285, 0.07])
        return np.array([[a, c], [c, b]])

    a, b = coupled(rng), coupled(rng)
    extra = np.random.default_rng([427, seed])
    c, d = coupled(extra), coupled(extra)
    u, v = np.meshgrid(2 * np.pi * np.arange(W) / W, 2 * np.pi * np.arange(H) / H)
    m = np.eye(2) + sum(
        (1 - np.cos(w))[..., None, None] * k
        for w, k in zip((u, v, u + v, u - v), (a, b, c, d))
    )
    lag = np.random.default_rng([9218, seed, 2])
    turn = lag.uniform(size=commands.shape) < 0.44 * np.exp((abs(commands) - 33) / 5)
    load = commands - W * np.sign(commands) * turn
    spectrum = np.fft.fft2(load, axes=(0, 1))
    slopes = np.fft.ifft2(
        np.linalg.solve(m, spectrum[..., None])[..., 0], axes=(0, 1)
    ).real
    horizontal = np.array([-2, -1, 1, 2])
    vertical = rng.permutation([-3, -2, -1, 1, 2, 3])
    aa, bb = np.meshgrid(horizontal, vertical)
    a0, b0 = aa.ravel(), bb.ravel()
    settings = np.empty((24, 2, 2), int)
    settings[:, 0, 0] = 1 + a0 * b0
    settings[:, 0, 1] = a0
    settings[:, 1, 0] = b0
    settings[:, 1, 1] = 1
    pairs = [
        (4 * i + (2 - k), 4 * ((i + k) % 6) + 1 + k) for i in range(6) for k in (1, 2)
    ]
    stations = rng.permutation(pairs)
    ux, uy = rng.uniform(-0.875, 0.875, (2, 6, 4))
    ux -= ux.mean(axis=0)
    uy -= uy.mean(axis=1, keepdims=True)
    jitter = np.stack([(ux + aa * uy).ravel(), uy.ravel()], axis=1)
    jitter += np.sign(a0)[:, None] * [121, 66]
    return commands, a, b, slopes, stations, jitter, settings


def deviations(seed):
    return np.random.default_rng([46765, seed]).uniform(-2.2, 2.2, (H * W, 2))


def lens(rng):
    amplitude = rng.uniform(
        [0.22, 0.13, 0.22, 0.13, 0.10, 0.06, 0.10, 0.06],
        [0.34, 0.19, 0.34, 0.19, 0.16, 0.10, 0.16, 0.10],
    )
    phase = rng.uniform(-np.pi, np.pi, len(amplitude))
    return np.stack(
        (amplitude * np.cos(phase), amplitude * np.sin(phase)), axis=1
    ).reshape(4, 2, 2)


def project(position, warp):
    result = position.copy()
    for step in range(4):
        q = result[:, 1 - step % 2] * 2 * np.pi / P
        for j, (a, b) in enumerate(warp[step]):
            t = (1 + 2 * (step // 2) + j) * q
            result[:, step % 2] += a * np.cos(t) + b * np.sin(t)
    return result


def sensor(seed):
    rng = np.random.default_rng([3753, seed])
    pixel = rng.uniform(
        [-0.19, -0.19, -0.145, -0.06, 0.01], [0.19, 0.19, 0.145, 0.06, 0.09], (P, P, 5)
    )
    pixel[:, :, :3] -= pixel[:, :, :3].mean(axis=(0, 1))
    assert abs(pixel[:, :, :2]).max() <= 0.22 and abs(pixel[:, :, 2]).max() <= 0.18
    return pixel


def draw(path, raysets, warp, rng, pixel):
    yr, xr = np.indices((13, 13)).reshape(2, -1) - 6
    image = np.zeros((H * P, W * P))
    for rays in raysets:
        position = project(rays, warp)
        i, j = np.floor(position).astype(int).T
        x = i[:, None] + xr
        y = j[:, None] + yr
        dx, dy, _, logsig, _ = pixel[y % P, x % P].transpose(2, 0, 1)
        r2 = (x + dx - position[:, 0, None]) ** 2 + (y + dy - position[:, 1, None]) ** 2
        power = rng.uniform(7600, 11200, (len(position), 1))
        np.add.at(
            image,
            (y % (H * P), x % (W * P)),
            power * np.exp(-r2 / (2 * (0.81 * np.exp(logsig)) ** 2)),
        )
    gain = np.exp(np.tile(pixel[:, :, 2], (H, W)))
    alpha = np.tile(pixel[:, :, 4], (H, W))
    image = gain * image * (1 + alpha * image / 12000)
    assert image.max() < 65535
    Image.fromarray(np.rint(image).astype(np.uint16)).save(path)


def calibrate(folder, counts, seed):
    rng = np.random.default_rng([24937, seed])
    commands, a, b, slopes, stations, jitter, settings = setup(seed)
    v, u = np.indices((H, W))
    origin = np.stack([u, v], axis=-1).reshape(-1, 2) * P + 5
    optic = np.random.default_rng([42674, seed])
    warp = lens(optic)
    origin = origin + deviations(seed)
    pixel = sensor(seed)
    slopes = dynamics(folder, seed, slopes)
    for index, exposures in enumerate(stations):
        forms = [
            origin + slopes.reshape(-1, 2) @ settings[t].T + jitter[t]
            for t in exposures
        ]
        draw(Path(folder) / f"rack_{index:02d}.png", forms, warp, rng, pixel)
    cloud = optic.uniform(0, [P * W, P * H], (850, 2))
    dx = optic.uniform([100, 32], [160, 88])
    dy = optic.uniform([245, -80], [310, -25])
    draw(
        Path(folder) / "glass.png", [cloud, cloud + dx, cloud + dy], warp, optic, pixel
    )
    # Forward transport of spectral counts by periodic strip relays.
    r, c = np.indices((W, W))
    planes = np.asarray(counts).copy()
    for left, right in commands.transpose(0, 2, 1):
        planes = planes[:, r, (c - left[:, None]) % W]
        planes = planes[:, (r - right[None, :]) % W, c]
    return planes


def modes(seed):
    """Two angular resonances at each reciprocal cell of the elastic backing."""
    rng = np.random.default_rng([772851, seed])
    qy, qx = rng.integers([1, 1], [H, 34])
    y, x = np.indices((H, W))
    idx = y * W + x
    unique = np.minimum(idx, idx[(-y) % H, (-x) % W])
    freq = np.full((H * W, 2), -5.0)
    orientation = rng.uniform(-np.pi, np.pi, H * W)[unique]
    c, s = np.cos(orientation), np.sin(orientation)
    vectors = np.stack([np.stack([c, s], -1), np.stack([-s, c], -1)], axis=2)
    for m in range((H * W + 1) // 2):
        p = unique[(2 * m * qy) % H, (2 * m * qx) % W]
        row, col = divmod(p, W)
        for step in range(1000):
            val = rng.uniform([1.04, 1.64], [1.47, 2.07])
            if all(
                np.min(abs(val - freq[unique[(row + i * qy) % H, (col + i * qx) % W]]))
                >= (0.102 if abs(i) == 2 else 0.046)
                for i in (-4, -2, 2, 4)
            ):
                freq[p] = val
                break
        else:
            raise ArithmeticError("Insufficient separation")
    w = freq[unique]
    assert np.min(w) > 1
    for shift, gap in [(2, 0.10), (4, 0.04)]:
        move = (int(qy * shift), int(qx * shift))
        mask = unique != np.roll(unique, move, axis=(0, 1))
        assert abs(w - np.roll(w, move, axis=(0, 1)))[mask].min() >= gap
    stiff = np.einsum("...ji,...jk,...j->...ik", vectors, vectors, 2 - 2 * np.cos(w))
    amp = rng.uniform(0.72, 1.18, (H * W, 2))
    phi = rng.uniform(-np.pi, np.pi, (H * W, 2))
    psi = phi + rng.uniform(0.87, 2.25, (H * W, 2)) * rng.choice([-1, 1], (H * W, 2))
    phi[0] = psi[0] = 0.0
    sign = np.where(idx == unique, 1, -1)[..., None]
    p = amp[unique] * np.exp(1j * sign * phi[unique])
    v = amp[unique] * np.exp(1j * sign * psi[unique])
    return (qy, qx), stiff, w, vectors, p, v


def dynamics(folder, seed, slopes):
    rng = np.random.default_rng([813527, seed])
    (qy, qx), stiff, w, vect, p, v = modes(seed)
    k = np.fft.fft2(slopes, axes=(0, 1))
    equilibrium = np.fft.ifft2(
        np.linalg.solve(stiff, k[..., None])[..., 0], axes=(0, 1)
    ).real
    assert (
        abs(equilibrium).max() < 26
        and (3 * abs(equilibrium[:, :, 0]) + abs(equilibrium[:, :, 1])).max() < 88
    )
    # Free oscillations of the unloaded backing from separate initial conditions.
    up = np.einsum("rci,rcij->rcj", p, vect)
    now = np.einsum("rci,rcij->rcj", p * np.cos(w) + v * np.sin(w), vect)
    data = [up, now]
    for step in range(2, T):
        data.append(
            2 * data[-1] - data[-2] - np.einsum("rcij,rcj->rci", stiff, data[-1])
        )
    field = np.fft.ifft2(np.stack(data), axes=(1, 2), norm="ortho").real
    r, c = np.indices((H, W))
    err = rng.uniform(-0.23, 0.23, (H, W))
    angle = 2 * np.pi * (qy * r / H + qx * c / W) + err - err.mean()
    a, b, d = rng.uniform(
        [0.78, -0.033, 0.006], [1.22, 0.033, 0.018], (H, W, 3)
    ).transpose(2, 0, 1)
    a /= a.mean()
    assert a.min() >= 0.76 and a.max() <= 1.24 and np.max(abs(err - err.mean())) <= 0.25
    signal = field[..., 0] * np.cos(angle) + field[..., 1] * np.sin(angle)
    page = read_power(seed, signal * (a + signal * (b + d * signal)))
    Image.fromarray(np.rint(page).astype(np.uint16)).save(Path(folder) / "modes.png")
    return equilibrium


def interferometer(seed):
    rng = np.random.default_rng([15237, seed])
    while True:
        steps = rng.integers([1, 1, 1], [H, 34, T], (2, 3))
        if (
            all(len(set(a)) == 2 for a in steps.T)
            and np.gcd.reduce([T, *steps[:, 2]]) == 1
        ):
            break
    q, r, s = rng.uniform([-0.47, 0.27, 0.83], [-0.21, 0.55, 1.13])
    return steps, np.array([[1.0, q], [r, s]])


def read_power(seed, wave):
    steps, B = interferometer(seed)
    f = wave.transpose(1, 2, 0)
    diff = np.stack([np.roll(f, -v, (0, 1, 2)) - f for v in steps], axis=-1)
    e = diff @ np.linalg.inv(B).T
    drift = np.random.default_rng([7797, seed])
    order = np.r_[0, drift.permutation(np.arange(1, T))]
    offsets = drift.integers([0, 0], [H, W], (T, 2))
    offsets[0] = 0
    e = np.stack(
        [np.roll(e[:, :, k], p, (0, 1)) for k, p in zip(order, offsets)], axis=2
    )
    out = 19800 * np.arcsinh(abs(e))
    assert out.max() < 65535
    page = (
        out.transpose(3, 2, 0, 1)
        .reshape(2, 12, 15, H, W)
        .transpose(0, 1, 3, 2, 4)
        .reshape(24 * H, 15 * W)
    )
    return page
