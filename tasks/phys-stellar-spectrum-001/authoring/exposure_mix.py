"""Simulate delayed modes, spatial relays, calibration images and the display bus."""

import numpy as np
from axis_bench import axis_transform, bench, inverse_transform
from PIL import Image
from scipy.linalg import det

SIDE, N, M = 67, 35, 56


def apply(matrix, images):
    return (matrix @ images.reshape(len(images), -1)).reshape(-1, SIDE, SIDE)


def internal_response(u, p, q):
    # Periodic memory along a straight and a slanted scan line.
    row = np.exp(-2j * np.pi / SIDE * np.arange(SIDE))[None, :, None]
    col = np.exp(-2j * np.pi / SIDE * np.arange(SIDE // 2 + 1))[None, None, :]
    gain = (1 - p - q) / (1 - p * row - q * row * col)
    w = np.fft.irfft2(np.fft.rfft2(u) * gain, s=(SIDE, SIDE))
    last = np.roll(w, 1, axis=1)
    return np.concatenate(
        [
            0.4 * np.tanh(w / 0.4),
            np.hypot(0.12, last) - 0.12,
            np.hypot(0.10, (w - last) / 2) - 0.10,
        ]
    )


def rotations(rng, count):
    # Positive determinant and Haar orientation.
    q, r = np.linalg.qr(rng.normal(size=(count, N, N)))
    q = q * np.sign(np.diagonal(r, axis1=-2, axis2=-1))[:, None, :]
    signs = np.sign(np.array([det(a) for a in q]))
    assert np.all(abs(signs) == 1)
    q[:, :, 0] *= signs[:, None]
    return q


def mode_settings(rng):
    A, B, C, D = rotations(rng, 4 * SIDE).reshape(4, SIDE, N, N)
    A[0] = B[0] = C[0] = np.eye(N)
    D[:3] = np.eye(N)
    t = rotations(rng, 2)
    left, right = rotations(rng, 2)
    pupil = (left * rng.uniform(0.33, 0.89, N)) @ right

    return A, B, C, D, t, pupil


def disperser(folder, modes, rng, gauges, axes):
    A, B, C, D, t, pupil = mode_settings(rng)
    # Record the two balanced covariance monitors before the feedback.
    if folder is not None:
        amp = np.triu(gauges.uniform(0.72, 1.28, (N, N)), 1)
        amp = amp + amp.T + np.eye(N)
        leak = gauges.uniform(-0.131, 0.131, (N, N))
        np.fill_diagonal(leak, 0)

        tri = np.triu_indices(N)
        grid = np.array(
            [(i, 0) for i in range(SIDE)]
            + [(0, j) for j in range(1, SIDE)]
            + [(i, j) for i in range(1, SIDE) for j in range(1, SIDE) if min(i, j) < 3]
        )
        i, j = grid.T
        field = A[i] @ B[j] @ C[i] @ D[j]
        switch = np.random.default_rng(gauges.integers(1, 2**62))
        banks = np.concatenate(
            [t[:, None], rotations(switch, 6).reshape(2, 3, N, N)], axis=1
        )
        pair = np.concatenate(
            [switch.permutation(np.arange(n) % 16) for n in (133, 260)]
        )
        for index, codes in enumerate((pair // 4, pair % 4)):
            reference = banks[index, codes]
            S = pupil @ field @ reference.swapaxes(-2, -1) @ pupil.T
            sym = (S + S.transpose(0, 2, 1)) / 2
            self_terms = np.diagonal(sym, axis1=-2, axis2=-1)
            beam = (
                amp * sym
                + leak * self_terms[:, :, None]
                + leak.T * self_terms[:, None, :]
            )
            pixels = np.rint(32768 + 60000 * beam[:, tri[0], tri[1]])
            assert pixels.min() >= 0 and pixels.max() < 65536
            rng.shuffle(pixels[133:])
            Image.fromarray(pixels.astype(np.uint16)).save(
                folder / f"monitor_{index}.png"
            )
    else:
        # Consume the same sweep permutations when omitting the side records.
        for _ in range(2):
            rng.permutation(260)
    spectrum = axis_transform(modes, axes).transpose(1, 2, 0)[..., None]
    result = A[:, None] @ (B @ (C[:, None] @ (D @ spectrum)))
    return inverse_transform(result[..., 0].transpose(2, 0, 1), axes), pupil


def mix(folder, counts, seed=778132):
    """Render four calibration images and return the 56-channel display."""
    assert counts.shape == (N, SIDE, SIDE)
    assert np.all(counts.sum((1, 2)) == 2500)
    rng = np.random.default_rng(seed)
    modes = counts - 2500 / SIDE**2
    for stage in range(6):
        basis = np.linalg.qr(rng.normal(size=(N, N)))[0][:, : 17 + stage % 2]
        delayed = np.roll(modes, (1, stage % 2), axis=(1, 2))
        modes = delayed + apply(basis @ basis.T, modes - delayed)

    spectrum, pupil = disperser(
        folder, modes, rng, np.random.default_rng([8127, seed]), bench(folder, seed)
    )
    matrix = rng.normal(0, 0.064, size=(3, M, N))
    matrix[:, :N] += (pupil - matrix[:, :N].sum(axis=0)) / 3
    drive = sum(
        apply(h, np.roll(spectrum.reshape(N, -1), i, axis=1))
        for i, h in enumerate(matrix)
    )

    mixer = np.hstack(
        [a * np.linalg.qr(rng.normal(size=(M, M)))[0] for a in [0.21, 0.39, 0.29]]
    )
    a = rng.uniform(0.035, 0.815, size=(M, 1, 1))
    b = rng.uniform(0.04, 0.96, size=(M, 1, 1))
    p, q = a * b, a * (1 - b)
    u = drive.copy()
    for _ in range(200):
        v = drive - apply(mixer, internal_response(u, p, q))
        step = np.max(np.abs(v - u))
        u = v
        if step < 1e-13:
            break
    assert step < 1e-13
    images = 3.25 + u
    assert images.min() > 0 and images.max() < 12
    return images
