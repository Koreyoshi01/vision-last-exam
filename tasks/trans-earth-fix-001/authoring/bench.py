"""Dual-head interferometer with curved imaging and unknown station responses."""

import json

import numpy as np
from PIL import Image

N = 1080
F = 34000.0
R = np.sin(np.deg2rad(7))


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def sky(assets):
    stars = unit(np.random.default_rng(4706281).normal(size=(5000, 3)))
    rng = np.random.default_rng(457371)
    radii = rng.uniform(0.04, R, 18)
    phi = rng.uniform(0, 2 * np.pi, len(radii))
    pilot = radii[:, None] * np.column_stack([np.cos(phi), np.sin(phi)])
    rng.shuffle(pilot)
    for fname, array in [("sky", stars), ("pilot", pilot)]:
        (assets / (fname + ".json")).write_text(
            json.dumps(array.round(12).tolist(), separators=(",", ":")) + "\n"
        )
    layout = array_layout()
    (assets / "array.json").write_text(
        json.dumps(np.sort(layout, axis=1).tolist(), separators=(",", ":")) + "\n"
    )
    return stars, pilot, layout, np.random.default_rng(8162159)


def array_layout(seed=7416847):
    rng = np.random.default_rng(seed)
    out = []
    steps = np.array([0, 1, 37, 613])
    for _ in range(2):
        coords = set()
        while len(coords) < 240:
            row = rng.integers(-5100, 4500) + steps
            if coords.isdisjoint(row):
                coords.update(row)
        out.append(rng.permutation(sorted(coords)))
    return np.array(out)


def visibility(g, u, v):
    a = np.exp((2j * np.pi / N) * np.outer(u, g[:, 0]))
    b = np.exp((2j * np.pi / N) * np.outer(v, g[:, 1]))
    return a @ b.T


def mix(rng, n):
    a = rng.normal(size=(n, 2, 2)) + 1j * rng.normal(size=(n, 2, 2))
    l, _, r = np.linalg.svd(a)
    return (l * rng.uniform(0.65, 1.3, (n, 1, 2))) @ r


def exposure(groups, layout, rng):
    u, v = layout
    x = mix(rng, len(u))
    y = mix(rng, len(v))
    data = np.einsum(
        "iar,ijr,jbr->ijab",
        x,
        np.stack([visibility(g, u, v) for g in groups], axis=2),
        y.conj(),
    )
    # Interleave the two outputs for every receiver along both axes.
    matrix = data.transpose(0, 2, 1, 3).reshape(2 * len(u), 2 * len(v))
    pixels = np.rint(np.hstack((matrix.real, matrix.imag)) * 800) + 32768
    assert pixels.min() > 0 and pixels.max() < 65535
    return pixels.astype(np.uint16)


def expose(path, points, layout, rng):
    pixels = exposure(points, layout, rng)
    # Same correlator switch schedule within an exposure pair.
    index = int(path.stem[-2:])
    off = np.random.default_rng(720191 + index).random((240, 240)) > 0.63
    off = np.repeat(np.repeat(off, 2, axis=0), 2, axis=1)
    pixels[np.hstack([off, off])] = 0
    Image.fromarray(pixels).save(path)


def project(points, A, k, m):
    x, y = points.T
    return np.column_stack([x, y + x * x * (k + m * x)]) @ A.T


def capture(model, vector, path, rng):
    stars, pilot, layout, electronics = model
    # Independent instrument calibration leaves the catalog and pose stream fixed.
    optics = np.random.default_rng(1872031 + int(path.stem[-2:]))
    radial = unit(np.array(vector))
    axis = unit(np.cross(radial, rng.normal(size=3)))
    sky_groups, cal_groups = [], []
    for head, z in enumerate((axis, np.cross(radial, axis))):
        x = unit(np.cross(z, rng.normal(size=3)))
        y = np.cross(z, x)
        rays = stars @ np.stack([x, y, z]).T
        keep = (rays[:, 2] > np.cos(np.deg2rad(7))) & (
            rng.uniform(size=len(stars)) > 0.15
        )
        centers = list(rays[keep, :2])
        for _ in range(5 + head):
            phi = rng.uniform(0, 2 * np.pi)
            centers.append(
                R * np.sqrt(rng.random()) * np.array([np.cos(phi), np.sin(phi)])
            )
        A = F * np.eye(2) + rng.uniform(-4400, 4400, (2, 2))
        k = optics.uniform(1.05, 1.95)
        m = optics.uniform(-8, 8)
        sky_groups.append(project(np.array(centers), A, k, m))
        cal_groups.append(project(pilot, A, k, m))
    expose(
        path.with_name(path.name.replace("sky", "cal")), cal_groups, layout, electronics
    )
    expose(path, sky_groups, layout, electronics)
