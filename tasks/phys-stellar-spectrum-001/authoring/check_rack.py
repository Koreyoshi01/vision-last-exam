"""Check angular support and discreteness conditional on the fitted camera."""

import itertools
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image
from scipy.linalg import qr
from scipy.spatial import cKDTree

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "solution"))
import hartmann as h
from rack import calibrate, deviations, modes, sensor, setup


def support_bound(planes, s, actual, tol=0.00008):
    # Every candidate must explain eight station detections, including one
    # well separated triple with a repeated vertical magnification.
    trees = [cKDTree(p, boxsize=h.box) for p, _, _ in planes]
    mats = [h.angular(a, b) for _, a, b in planes]
    measured = np.stack(
        [
            tree.query((h.origin + actual @ m.T) % h.box, p=np.inf)[0]
            for tree, m in zip(trees, mats)
        ]
    )
    visible = measured <= tol
    count = np.zeros(len(actual), int)
    for i, j in itertools.combinations(range(len(planes)), 2):
        _, a, b = planes[i]
        _, v, d = planes[j]
        if d != b:
            continue
        for k, (_, _, r) in enumerate(planes):
            if r != b and 2 / abs(a - v) + 2 * abs(b) / abs(b - r) <= 1.8:
                count += visible[i] & visible[j] & visible[k]
    print(
        "Generated minimum station count",
        visible.sum(0).min(),
        "minimum qualifying triples",
        count.min(),
    )
    assert visible.sum(0).min() >= 8 and count.min() >= 1
    # Enumerate all qualifying triples directly from the fitted centroids.
    p, q = h.triples(planes, tol + 1e-10)
    delta = abs(p[:, 3] - q[:, 3])
    gain = 2 / p[:, 4] + 2 * abs(p[:, 3]) / delta
    keep = gain <= 1.8 + 1e-8
    site, est = h.hypothesize(p[keep], q[keep])
    error = (tol + 1e-9) * np.column_stack(
        [
            2 / delta[keep],
            gain[keep],
            np.full(keep.sum(), 7.0),
            np.full(keep.sum(), 3.0),
        ]
    )
    score = np.zeros(len(est), int)
    # The coarse interval must contain a compatible center wherever that
    # station forms part of the support. Retain extra coincidences safely.
    for tree, m in zip(trees, mats):
        x = (h.origin[site] + est @ m.T) % h.box
        dist = tree.query(x, p=np.inf)[0]
        allowance = np.max(error @ abs(m).T, axis=1) + tol + 1.0e-9
        score += dist <= allowance
    good = score >= 8
    assert np.min(np.bincount(site[good], minlength=len(s))) > 0
    upper = (abs(est[:, :2] - s[site, :2]) + error[:, :2]).max(1)
    radius = np.zeros(len(s))
    np.maximum.at(radius, site[good], upper[good])
    print(
        "Number of triples",
        len(est),
        "supported",
        good.sum(),
        "tilt bound mean and max",
        radius.mean(),
        radius.max(),
    )
    return radius


def modal_bound(s, stiff, radius, tol):
    impulse = np.fft.ifft2(stiff, axes=(0, 1))
    row_sum = abs(impulse).sum(axis=(0, 1, 3)).max()
    kernel = abs(impulse).sum(3)
    transfer = np.fft.ifft2(
        np.fft.fft2(kernel, axes=(0, 1))
        * np.fft.fft2(radius.reshape(h.H, h.W))[..., None],
        axes=(0, 1),
    ).real.max()
    # Parseval and Cauchy--Schwarz give a pointwise bound for the
    # perturbation from the complete modal error field.
    amplitude = np.linalg.norm(s) + np.sqrt(2) * np.linalg.norm(radius)
    spectral = tol * amplitude / np.sqrt(len(s))
    print(
        "Elastic kernel row sum",
        row_sum,
        "tilt contribution",
        transfer,
        "modal contribution",
        spectral,
    )
    return transfer + spectral + 1.0e-8


def integer_bound(s, expected, radius):
    panel = s.reshape(h.H, h.W, 2)

    def diff(dl, dc):
        return panel - 0.5 * (
            np.roll(panel, (dl, dc), axis=(0, 1))
            + np.roll(panel, (-dl, -dc), axis=(0, 1))
        )

    x = np.concatenate(
        [diff(0, 1), diff(1, 0), diff(1, 1), diff(-1, 1)], axis=2
    ).reshape(-1, 8)
    eps = radius * (1 + 8 * (0.285 + 0.07)) + 1e-8
    for k in [0, 1]:
        y = s[:, k]
        center = np.tile([0.185, 0.0] if not k else [0.0, 0.185], 4)
        half = np.tile([0.1, 0.07] if not k else [0.07, 0.1], 4)
        mid = y + x @ center
        width = eps + abs(x) @ half
        size = (
            np.minimum(66, np.floor(mid + width))
            - np.maximum(-66, np.ceil(mid - width))
            + 1
        )
        for power in np.linspace(1.7, 0.8, 10):
            piv = qr((x / size[:, None] ** power).T, pivoting=True, mode="economic")[2][
                :8
            ]
            lim = eps * (1 + abs(x @ np.linalg.inv(x[piv])).sum(1))
            if lim.max() < 0.49 and np.prod(size[piv]) < 12000000:
                break
        else:
            raise ValueError("Need stronger pivots")
        mat = x[piv]
        inv = np.linalg.inv(mat)
        assert np.linalg.cond(mat) < 100
        val = y[piv] + mat @ center
        spread = eps + abs(mat) @ half
        lower = np.ceil(val - spread).astype(int)
        upper = np.floor(val + spread).astype(int)
        low = np.maximum(-66, lower)
        high = np.minimum(66, upper)
        shape = high - low + 1
        total = np.prod(shape)
        limit = eps * (1 + abs(x @ inv).sum(1))
        assert limit.max() < 0.5
        survivors = []
        for start in range(0, total, 16384):
            options = (
                np.stack(
                    np.unravel_index(
                        np.arange(start, min(total, start + 16384)), shape
                    ),
                    axis=1,
                )
                + low
            )
            q = (options - y[piv]) @ inv.T
            q = q[(abs(q - center) <= half + eps * abs(inv).sum(1)).all(1)]
            for i in range(len(x)):
                if not len(q):
                    break
                u = y[i] + q @ x[i]
                q = q[abs(u - u.round()) <= limit[i]]
            survivors.extend(q)
        q = survivors
        assert len(q) == 1
        v = y + x @ q[0]
        assert np.all(abs(v - v.round()) <= limit)
        assert np.array_equal(
            (v.round().astype(int) + 33) % 67 - 33, expected[:, :, k].ravel()
        )
        print(
            "Component",
            k,
            "initial choices",
            total,
            "survivors",
            len(q),
            "maximum allowance",
            limit.max(),
        )


def inspect(folder):
    images = [
        np.asarray(Image.open(folder / f"rack_{i:02d}.png"), float) for i in range(12)
    ]
    glass = np.asarray(Image.open(folder / "glass.png"), float)
    cam = h.fit_camera(images + [glass])

    def observed(name):
        return h.spots(np.asarray(Image.open(folder / name), float), cam)

    coeff = h.fit_glass(observed("glass.png"))
    planes = h.sort_planes(
        [h.dewarp(observed(f"rack_{i:02d}.png"), coeff) % h.box for i in range(12)]
    )
    s = h.fit(planes)
    stiff = h.analyze(folder)
    panel = h.rephase(s[:, :2], stiff)
    inferred = h.recover(panel)
    # Inspect the generator only after reconstruction.
    commands, _, _, actual, *_ = setup(492853)
    k = modes(492853)[1]
    print("Max camera parameter error", abs(cam - sensor(492853)).max())
    print("Max modal stiffness error", abs(stiff - k).max())
    modal_tol = 0.00014
    print("Modal Frobenius error", np.linalg.norm(stiff - k))
    assert np.linalg.norm(stiff - k) < modal_tol
    actual = np.fft.ifft2(
        np.linalg.solve(k, np.fft.fft2(actual, axes=(0, 1))[..., None])[..., 0],
        axes=(0, 1),
    ).real
    np.testing.assert_array_equal(inferred, commands)
    full = np.c_[actual.reshape(-1, 2), deviations(492853)]
    print("Worst estimated tilt error", abs(full[:, :2] - s[:, :2]).max())
    radius = support_bound(planes, s, full)
    propagated = modal_bound(s[:, :2], stiff, radius, modal_tol)
    integer_bound(panel, inferred, propagated)
    print("All", inferred.size, "setpoints confirmed")


def alternate():
    with TemporaryDirectory() as work:
        x = np.random.default_rng(8192).poisson(0.55, (35, 67, 67))
        for seed in [0, 1, 2]:
            y = calibrate(Path(work), x, seed)
            z = h.rectify(Path(work), y)
            np.testing.assert_array_equal(z, x)
            print("Alternative", seed, "all", x.size, "test counts restored")


if __name__ == "__main__":
    inspect(root / "environment/assets")
    alternate()
