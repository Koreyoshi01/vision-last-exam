"""Synthetic photonic relays, normalized flat fields and paired-source exposures."""

import json

import numpy as np
from lamps import render
from PIL import Image
from shaper import observe

N = 240
DEPTH = 4


def relay_setup(arm, seed=251094):
    rng = np.random.default_rng([seed, arm])

    def modes():
        return np.linalg.qr(rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)))[0]

    h = (modes() * rng.uniform(0.63, 1.39, N)) @ modes()
    h /= np.linalg.norm(h, axis=1)[:, None]
    match = []
    masks = []

    def connected(first, second):
        walk = first[second].tolist()
        start = 0
        for _ in range(N // 2 - 1):
            start = walk[start]
            if not start:
                return False
        return True

    while len(match) < DEPTH:
        a, b = rng.permutation(N).reshape(2, -1)
        p = np.zeros(N, int)
        p[a], p[b] = b, a
        if any(not connected(p, other) for other in match):
            continue
        j = np.zeros((N, N), complex)
        j[a, b] = np.exp(2j * np.pi * rng.random(N // 2))
        j[b, a] = j[a, b].conj()
        match.append(p)
        masks.extend([j, -j])
    return h, np.asarray(match), np.asarray(masks), rng.permutation(2 * DEPTH)


def screen(c, seed, arm, k):
    directions = np.array(
        [
            [17.34, -11.05, 8.17],
            [32.19, -12.83, 8.49],
            [16.96, 5.83, 7.04],
            [17.19, -9.93, 26.13],
            [1.98, 4.11, -6.11],
            [9.05, -7.52, -23.86],
            [-14.54, 2.21, 17.31],
            [-18.65, -19.84, -7.72],
        ]
    )
    offsets = np.random.default_rng([99261, seed, arm]).uniform(-0.5, 0.5, (3, N))
    offsets[:, 0] = 0
    factors = np.exp(2j * np.pi * (directions[k] @ offsets))
    return factors[:, None] * c * factors[None, :].conj()


def illuminate(assets, seed=251094):
    hardware = []
    panel = []
    for arm in range(2):
        h, maps, masks, order = relay_setup(arm, seed)
        hardware.append(h)
        panel.append(maps.tolist())
        for k, j in enumerate(masks[order]):
            c = h @ (np.eye(N) + j) @ h.conj().T
            scale = np.sqrt(np.diag(c).real)
            corr = c / scale[:, None] / scale
            Image.fromarray(render(screen(corr, seed, arm, k), seed, arm, k)).save(
                assets / f"lamp_{arm}_{k}.png"
            )
    (assets / "panel.json").write_text(json.dumps(panel, separators=(",", ":")) + "\n")
    beam = observe(assets)
    return [u @ h for u, h in zip(beam, hardware)]


def combine(m, hardware):
    h, g = hardware
    return np.stack(
        [
            np.stack([h @ m[:, :, a, b] @ g.conj().T for b in range(2)], axis=-1)
            for a in range(2)
        ],
        axis=2,
    )
