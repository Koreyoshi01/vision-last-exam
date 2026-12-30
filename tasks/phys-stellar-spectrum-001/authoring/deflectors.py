"""Telecentric scan of the programmable deflector surface."""

from pathlib import Path

import numpy as np
from PIL import Image

H, W = 35, 67
COUNT = 127


def maps(seed):
    rng = np.random.default_rng([seed, 74971])
    return rng.integers(67, size=(H, W, 2))


def shifts(rng):
    # Stage design condition. Include all relative translations, independent
    # of the surface, the readout and the scene.
    while True:
        ids = np.r_[0, rng.choice(np.arange(1, H * W), COUNT - 1, replace=False)]
        r, c = np.divmod(ids, W)
        dr = (r[:, None] - r) % H
        dc = (c[:, None] - c) % W
        if len(np.unique(dr * W + dc)) == H * W:
            return np.stack([r, c], 1)


def scan(path, seed):
    m = maps(seed)
    rng = np.random.default_rng([seed, 821841])
    d = shifts(rng)
    r, c = np.indices((H, W))
    bench = np.stack([(r * r + c + 2 * r * c) % 67, (r + c * c + 3 * r * c) % 67], -1)
    patterns = np.stack([np.roll(m, (-i, -j), axis=(0, 1)) for i, j in d] + [bench])
    phase = patterns.reshape(-1, H * W, 2) * (2 * np.pi / W)
    signals = np.concatenate([np.cos(phase), np.sin(phase)], -1)

    def rotation():
        return np.linalg.qr(rng.normal(size=(H * W, 4, 4)))[0]

    B = (rotation() * rng.uniform(7100, 13600, (H * W, 1, 4))) @ rotation()
    offset = rng.uniform(26000, 39000, (H * W, 4))
    beats = (signals[:, :, [0, 2], None] * signals[:, :, None, [1, 3]]).reshape(
        len(patterns), H * W, 4
    )
    D = (rotation() * rng.uniform(650, 1400, (H * W, 1, 4))) @ rotation()
    C = (rotation() * rng.uniform(0.023, 0.072, (H * W, 1, 4))) @ rotation()
    light = (
        np.einsum("sij,tsj->tsi", B, signals)
        + np.einsum("sij,tsj->tsi", D, beats)
        + offset
    )
    value = light
    for _ in range(14):
        value = light + np.einsum("sij,tsj->tsi", C, np.roll(value, 1, axis=0) - 32768)
    assert (
        np.max(
            abs(
                value
                - light
                - np.einsum("sij,tsj->tsi", C, np.roll(value, 1, axis=0) - 32768)
            )
        )
        < 1e-8
    )
    assert value.min() > 0 and value.max() < 65535
    rows = np.rint(value[:, rng.permutation(H * W)]).astype(np.uint16)
    image = (
        rows.reshape(16, 8, H, W, 4).transpose(0, 2, 1, 4, 3).reshape(16 * H, 32 * W)
    )
    Image.fromarray(image).save(Path(path) / "scan.png")
