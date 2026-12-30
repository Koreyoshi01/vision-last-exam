"""Periodic optical readout with one spatially dispersed point response."""
import json
import numpy as np
from PIL import Image

N = 1080
F = 34000.0
R = np.tan(np.deg2rad(7))


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def dots(centers, strengths):
    signal = np.zeros((N, N))
    yy, xx = np.mgrid[-8:9, -8:9]
    for (cx, cy), a in zip(centers, strengths):
        x, y = round(cx) + xx, round(cy) + yy
        signal[y % N, x % N] += a * np.exp(-((x-cx)**2+(y-cy)**2)/(2*1.45**2))
    return signal


def sky(assets):
    stars = unit(np.random.default_rng(4706281).normal(size=(5000, 3)))
    rng = np.random.default_rng(457371)
    # The inner pilots constrain translation and linear response before distortion.
    radii = np.r_[rng.uniform(.003, .038, 18), rng.uniform(.042, R, 36)]
    phi = rng.uniform(0, 2*np.pi, len(radii))
    pilot = radii[:, None] * np.column_stack([np.cos(phi), np.sin(phi)])
    rng.shuffle(pilot)
    for fname, array in [("sky", stars), ("pilot", pilot)]:
        (assets / (fname + ".json")).write_text(json.dumps(array.round(12).tolist(), separators=(",", ":")) + "\n")
    # One acquisition uses 19 fixed integer beam shifts. The reference measures all lobes.
    lobes = rng.integers(15, N-15, (19, 2))
    calibration = dots(lobes, np.full(len(lobes), 180))
    Image.fromarray(np.rint(calibration + 2).astype(np.uint8)).save(assets / "kernel.png")
    return stars, pilot, lobes


def capture(model, vector, path, rng):
    stars, pilot, lobes = model
    radial = unit(np.array(vector))
    axis = unit(np.cross(radial, rng.normal(size=3)))
    centers = []
    for z in (axis, np.cross(radial, axis)):
        x = unit(np.cross(z, rng.normal(size=3)))
        y = np.cross(z, x)
        rays = stars @ np.stack([x, y, z]).T
        keep = (rays[:, 2] > np.cos(np.deg2rad(7))) & (rng.uniform(size=len(stars)) > 0.15)
        u, v, w = rays[keep].T
        centers.extend(np.column_stack([u, v])/w[:, None])
    for _ in range(11):
        phi = rng.uniform(0, 2*np.pi)
        centers.append(R*np.sqrt(rng.random())*np.array([np.cos(phi), np.sin(phi)]))
    b = rng.uniform(-40, 40, 2)
    A = F*np.eye(2) + rng.uniform(-650, 650, (2, 2))
    k = rng.uniform(-1.8, 1.8)
    for q, fname in [(np.array(centers), path), (pilot, path.with_name(path.name.replace("sky", "cal")))]:
        p = b + (q @ A.T) * (1 + k*(q*q).sum(axis=1)[:, None])
        positions = p[:, None] * [1, -1] + lobes
        fluxes = rng.uniform(80, 144, len(q)).repeat(len(lobes))
        signal = dots(positions.reshape(-1, 2), fluxes)
        counts = rng.poisson((signal+2)*70)/70 + rng.normal(0, .21, signal.shape)
        Image.fromarray(np.rint(counts).clip(0, 255).astype(np.uint8)).save(fname)
