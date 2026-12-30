"""Dual-head interferometer with curved imaging and unknown station responses."""

import json

import numpy as np
import sensor
from array_mount import array_layout
from optics import project_pair
from PIL import Image
from relay_optics import combine, illuminate
from survey_optics import survey

N = 1080
F = 34000.0
R = np.sin(np.deg2rad(7))


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def sky(assets, relay_seed=251094, array_seed=7416847):
    sensor.calibrate(assets)
    stars = unit(np.random.default_rng(4706281).normal(size=(5000, 3)))
    rng = np.random.default_rng(457371)
    radii = rng.uniform(0.04, R, 18)
    phi = rng.uniform(0, 2 * np.pi, len(radii))
    pilot = radii[:, None] * np.column_stack([np.cos(phi), np.sin(phi)])
    rng.shuffle(pilot)
    for fname, array in [("sky", survey(stars)), ("pilot", pilot)]:
        (assets / (fname + ".json")).write_text(
            json.dumps(
                array.round(14 if fname == "sky" else 12).tolist(),
                separators=(",", ":"),
            )
            + "\n"
        )
    layout = array_layout(array_seed)
    (assets / "array.json").write_text(
        json.dumps(layout.tolist(), separators=(",", ":")) + "\n"
    )
    return (
        stars,
        pilot,
        layout,
        (np.random.default_rng(8162159), illuminate(assets, relay_seed)),
    )


def visibility(groups, taps, mixer):
    # Three positions of each six-mode port receive both independent sky fields.
    result = []
    for index, points in enumerate(groups):
        phasors = np.exp((2j * np.pi / N) * (taps @ points.T)).reshape(80, 3, -1)
        result.append(mixer[:, :, 3 * index : 3 * index + 3] @ phasors)
    return np.concatenate(result, axis=2).reshape(480, -1)


def mix(rng, n):
    size = (n // 3, 6, 6)
    left, _, right = np.linalg.svd(rng.normal(size=size) + 1j * rng.normal(size=size))
    return (left * rng.uniform(0.77, 1.17, (size[0], 1, 6))) @ right


def exposure(groups, layout, rng):
    x, y = (visibility(groups, taps, mix(rng, len(taps))) for taps in layout)
    blocks = (x @ y.T).reshape(240, 2, 240, 2).transpose(0, 2, 1, 3)

    # Each digital correlator mixes all four complex readout channels.
    size = (20, 20, 4, 4)
    left, _, right = np.linalg.svd(rng.normal(size=size) + 1j * rng.normal(size=size))
    frames = (
        ((left * rng.uniform(0.68, 1.12, (20, 20, 1, 4))) @ right)
        .repeat(12, 0)
        .repeat(12, 1)
    )
    e, _, h = np.linalg.svd(rng.normal(size=size) + 1j * rng.normal(size=size))
    other = (e @ h).repeat(12, 0).repeat(12, 1)
    z = blocks.reshape(240, 240, 4, 1)
    return (frames @ z + 0.125 * other @ z.conj()).reshape(240, 240, 2, 2)


def expose(path, points, layout, electronics):
    rng, hardware = electronics
    m = exposure(points, layout, rng)
    index = int(path.stem[-2:])
    off = np.random.default_rng(720191 + index).random((240, 240)) > 0.63
    m[off] = 0
    data = combine(m, hardware)
    matrix = data.transpose(0, 2, 1, 3).reshape(480, 480)
    pixels = np.rint(np.hstack([matrix.real, matrix.imag]) * 1050) + 32768
    assert pixels.min() >= 0 and pixels.max() < 65536
    Image.fromarray(sensor.encode(pixels.astype(np.uint16))).save(path)


def capture(model, vector, path, rng, roll_change=0.0, record=None, second_change=0.0):
    from optics import retime, scanner

    stars, pilot, layout, electronics = model
    # Independent instrument calibration leaves the catalog and pose stream fixed.
    optics = np.random.default_rng(1872031 + int(path.stem[-2:]))
    radial = unit(np.array(vector))
    axis = unit(np.cross(radial, rng.normal(size=3)))
    sky_groups, cal_groups = [], []
    for head, z in enumerate((axis, np.cross(radial, axis))):
        x = unit(np.cross(z, rng.normal(size=3)))
        index = int(path.stem[-2:])
        theta = np.random.default_rng([73241915, index, head]).uniform(-np.pi, np.pi)
        if head == 0:
            theta += np.deg2rad(roll_change)
        elif second_change:
            theta += np.deg2rad(second_change)
        x = x * np.cos(theta) + np.cross(z, x) * np.sin(theta)
        y = np.cross(z, x)
        if head == 0:
            leading = np.arctan2(radial @ y, radial @ x)
        else:
            twist = np.degrees(leading - np.arctan2(radial @ y, radial @ x)) % 360
        rays = stars @ np.stack([x, y, z]).T
        keep = (rays[:, 2] > np.cos(np.deg2rad(7))) & (
            rng.uniform(size=len(stars)) > 0.15
        )
        assert keep.sum() >= 7
        centers = list(rays[keep, :2])
        # Keep the pose and illumination stream fixed across hardware variants.
        rng.random(2 * (5 + head))
        A = F * np.eye(2) + rng.uniform(-4400, 4400, (2, 2))
        k = optics.uniform(1.05, 1.95)
        m = optics.uniform(-8, 8)
        field, plaque = project_pair(np.array(centers), pilot, index, head, A, k, m)
        sky_groups.append(retime(field, scanner(index)))
        cal_groups.append(retime(plaque, scanner(index)))
    if record is not None:
        record[f"cal_{index:02d}.png"] = cal_groups
        record[path.name] = sky_groups
    expose(
        path.with_name(path.name.replace("sky", "cal")), cal_groups, layout, electronics
    )
    expose(path, sky_groups, layout, electronics)
    return float(twist)
