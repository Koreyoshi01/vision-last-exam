"""Solve every camera fix using the unconnected catalog and the public exposures."""

import json
import sys
from pathlib import Path

import cv2
import earth_decode
import numpy as np
import tracker
from scipy.optimize import minimize


def atlas(path):
    points = np.array(json.loads(path.read_text()))
    lon, lat = points.T
    grid = np.zeros((360, 720))
    y = np.clip(np.rint(lat * 2).astype(int) + 180, 0, 359)
    x = np.rint(lon * 2).astype(int) % 720
    np.add.at(grid, (y, x), 1.0)
    return grid, points


def limb_fit(level, initial, radius, threshold, quantile=0.85):
    # The terminator can pull an area centroid toward the illuminated side.
    # Sample the outer haze at uniform bearings and fit the outer circular arc
    # by smoothed quantile regression. A shallow missing crescent then has
    # little influence on the center.
    a = np.linspace(0, 2 * np.pi, 1440, endpoint=False)
    unit = np.stack((np.cos(a), np.sin(a)), axis=-1)
    offsets = np.arange(-20, 14, 0.25)
    xy = np.array(initial) + unit[:, None] * (radius + offsets[None, :])[:, :, None]
    u, v = xy.transpose(2, 0, 1).astype(np.float32)
    samples = cv2.remap(level, u, v, cv2.INTER_LINEAR)
    outer = np.max(np.where(samples > threshold, offsets, -50), axis=1) + 0.125 + radius
    weights = np.ones(len(a))
    design = np.column_stack([unit, np.ones(len(a))])
    for _ in range(20):
        result = np.linalg.lstsq(
            design * weights[:, None], outer * weights, rcond=None
        )[0]
        delta = outer - design @ result
        weights = np.sqrt(
            np.where(delta > 0, quantile, 1 - quantile) / np.hypot(0.05, delta)
        )
    return np.array(initial) + result[:2], result[2]


def evidence(path):
    blue, green, red = earth_decode.image(path).astype(np.float32).transpose(2, 0, 1)
    # Initialize the limb with the area-equivalent radius of the visible haze.
    y, x = np.where(blue + green + red > 30)
    radius = np.sqrt(len(x) / np.pi)
    level = (blue + green + red) / 3
    seed = (x.mean(), y.mean())
    center, _ = limb_fit(level, seed, radius, 10)
    # Locate a stable part of the brighter arc for measuring range.
    # The effective scale was fitted on 12 separate full-disk exposures.
    _, scale = limb_fit(level, seed, radius, 60)
    # Water scatters blue. Soil and vegetation are relatively warm. Downweight
    # white clouds rather than interpreting every sharp edge as a shoreline.
    color = (blue - red) / (red + blue + 1)
    water = np.clip((color - 0.16) * 7, 0, 1) * np.clip((145 - red) / 55, 0, 1)
    land = np.clip((0.14 - color) * 10, 0, 1) * np.clip((135 - blue) / 48, 0, 1)

    def shoreline(scale):
        # Evidence that *both* materials are present in a neighborhood.
        return cv2.GaussianBlur(water, (0, 0), scale) * cv2.GaussianBlur(
            land, (0, 0), scale
        )

    return center, radius, shoreline, scale


def coarse(earth, center, radius, shoreline, diagnostics=False, high_pass=True):
    # Orthographically project a trial globe. Longitude becomes a cyclic
    # shift, so each latitude trial can score every meridian in one FFT.
    lat, lon = np.deg2rad(np.mgrid[-90:90:0.5, 0:360:0.5])
    x = np.cos(lat) * np.sin(lon)
    y = np.sin(lat)
    z = np.cos(lat) * np.cos(lon)
    u = np.rint(center[0] + radius * x).astype(int)
    ft = np.fft.rfft(earth, axis=1).conj()

    def corr(data):
        return np.fft.irfft((np.fft.rfft(data, axis=1) * ft).sum(0))

    # High-pass local evidence to avoid favoring entire cloud belts.
    heat = shoreline(4)
    if high_pass:
        heat = heat - cv2.GaussianBlur(heat, (0, 0), 22)
    scores = []
    for phi in range(-32, 33):
        s, c = np.sin(np.deg2rad(phi)), np.cos(np.deg2rad(phi))
        v = np.rint(center[1] - radius * (c * y - s * z)).astype(int)
        w = np.maximum(0, c * z + s * y - 0.25)
        f = heat[v, u]
        f = f - (w * f).sum() / w.sum()
        scores.append(corr(w * f) / np.sqrt(corr(w)))
    scores = np.array(scores)
    i, j = np.unravel_index(np.argmax(scores), scores.shape)
    result = np.array([i - 32.0, (180 - j / 2) % 360 - 180])
    return (result, scores) if diagnostics else result


def refine(first, points, center, radius, shoreline):
    # Reproject exact catalog coordinates, emphasizing the near side.
    lon, lat = np.deg2rad(points.T)
    x, y, z = np.cos(lat) * np.sin(lon), np.sin(lat), np.cos(lat) * np.cos(lon)
    # Move inward from the outer haze for surface registration only.
    radius -= 1.0
    best = first
    for scale in (7, 3):
        h = shoreline(scale)

        def cost(params):
            a, b = np.deg2rad(params)
            front = x * np.sin(b) + z * np.cos(b)
            u = (center[0] + radius * (x * np.cos(b) - z * np.sin(b))).astype(
                np.float32
            )
            v = (center[1] - radius * (y * np.cos(a) - front * np.sin(a))).astype(
                np.float32
            )
            w = np.maximum(0.0, y * np.sin(a) + front * np.cos(a) - 0.25)
            return -np.sum(w * cv2.remap(h, u, v, cv2.INTER_LINEAR).ravel()) / w.sum()

        vertices = best + np.array([[0, 0], [scale * 0.1, 0], [0, scale * 0.1]])
        best = minimize(
            cost,
            best,
            method="Nelder-Mead",
            options=dict(initial_simplex=vertices, xatol=0.002, maxiter=80),
        ).x
    return best


def main(root):
    grid, points = atlas(root / "coast.json")
    catalog = tracker.index(root)
    answer = {}
    for path in sorted(root.glob("view_*.jpg")):
        data = evidence(path)
        first = coarse(grid, *data[:3])
        lat, lon = refine(first, points, *data[:3])
        distance = 632246036 / data[3]
        image = root / f"sky_{path.stem[-2:]}.png"
        answer[path.stem] = dict(
            lat_deg=float(lat),
            lon_deg=float((lon + 180) % 360 - 180),
            range_km=float(distance),
            phase_deg=tracker.phase(catalog, image, lat, lon),
        )
    (root / "answer.json").write_text(json.dumps(answer, indent=2) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
