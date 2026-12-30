"""Untangle a folded optical star field without reading the source records."""

import io
import json
import subprocess
from itertools import permutations
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from events import groups
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation


def index(root):
    tmp = TemporaryDirectory()
    binary = Path(tmp.name) / "match"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            str(Path(__file__).with_name("match.cpp")),
            "-o",
            str(binary),
        ],
        check=True,
    )
    return (
        np.array(json.loads((root / "pilot.json").read_text())),
        np.array(json.loads((root / "sky.json").read_text())),
        binary,
        tmp,
    )


N = 1080
F = 34000
BOUND = 4400
STOP = np.cos(np.deg2rad(7))


def near(x):
    return (x + N / 2) % N - N / 2


def design(pilot):
    x, y = pilot.T
    return np.stack([x, y, x * x, x**3], axis=1)


def project(pilot, optics):
    A, k, m = optics
    x, y = pilot.T
    return np.column_stack([x, y + x * x * (k + m * x)]) @ A.T


def calibrate(pilot, positions, verbose=False):
    """Find the two-dimensional plate and the nonlinear slit coefficients."""
    from itertools import combinations

    if len(positions) < 16:
        raise ValueError("Too few pilot positions")
    basis = design(pilot)
    nominal = F * np.array([[1.0, 0], [0, 1], [0, 1.5], [0, 0]])
    # The four differences in each proposed ordered quintet must be
    # uniquely unwrapped about the nominal prediction in both coordinates.
    base = basis @ nominal
    guard = BOUND * np.abs(base[:, None] - base[None]).sum(2) / F
    guard += (F + BOUND) * (abs(basis[:, None, 2:] - basis[None, :, 2:]) @ [0.45, 8])
    candidates = []
    for i, row in enumerate(guard):
        ids = np.flatnonzero((row < 539) & (row > 0))
        for sel in combinations(ids, 4):
            d = basis[list(sel)] - basis[i]
            candidates.append((abs(np.linalg.det(d)), i, sel, d))
    available = np.array(list(permutations(range(len(positions) - 1), 4)))
    used = set()
    for _, i, sel, d in sorted(candidates, key=lambda v: -v[0]):
        if i in used or used.intersection(sel):
            continue
        used.update((i, *sel))
        inv = np.linalg.inv(d)
        z = positions
        for j, origin in enumerate(z):
            differences = near(np.delete(z, j, 0) - origin - (d @ nominal)[:, None])
            observed = differences[np.arange(4), available]
            fit = nominal + inv @ observed
            # Nonlinear terms must both be parallel to the second
            # sensor column. Reject unphysical fits before assignment.
            k = fit[:, 2, 1] / fit[:, 1, 1]
            m = fit[:, 3, 1] / fit[:, 1, 1]
            possible = np.abs(fit[:, :2] - nominal[:2]).max((1, 2)) < BOUND + 1
            possible &= (abs(k - 1.5) < 0.46) & (abs(m) < 8.1)
            possible &= abs(fit[:, 2, 0] - k * fit[:, 1, 0]) < 2
            possible &= abs(fit[:, 3, 0] - m * fit[:, 1, 0]) < 30
            for est in fit[possible]:
                pred = (basis - basis[i]) @ est + origin
                delta = near(z[None] - pred[:, None])
                errors = np.linalg.norm(delta, axis=2)
                good = errors.min(1) < 0.065
                idx = errors.argmin(1)[good]
                if len(idx) != len(z) or len(set(idx)) != len(z):
                    continue
                target = pred[good] + delta[good, idx]
                X = np.column_stack([basis[good], np.ones(len(z))])
                B = np.linalg.lstsq(X, target, rcond=None)[0]

                # Enforce proportionality on the final fit.
                def residual(t, rays=pilot[good], target=target):
                    optics = t[:4].reshape(2, 2), t[4], t[5]
                    return (project(rays, optics) + t[6:] - target).ravel()

                start = np.r_[B[:2].T.ravel(), B[2:4, 1] / B[1, 1], B[4]]
                result = least_squares(residual, start, x_scale="jac")
                miss = np.max(abs(result.fun))
                if miss > 0.002:
                    continue
                if verbose:
                    print("pilot support", len(z), "peak residual", miss)
                t = result.x
                return t[:4].reshape(2, 2), t[4], t[5]
    raise ValueError("No consistent pilot calibration")


def rotation(x, y):
    u, _, vt = np.linalg.svd(x.T @ y)
    return u @ np.diag([1, 1, np.linalg.det(u @ vt)]) @ vt


def hypotheses(binary, stars, spots, optics, limit):
    A, k, m = optics
    inv = np.linalg.inv(A.T)
    stream = io.StringIO()
    print(len(stars), len(spots), limit, k, m, file=stream)
    np.savetxt(stream, stars, fmt="%.15g")
    np.savetxt(stream, np.vstack([near(spots), N * np.eye(2)]) @ inv, fmt="%.15g")
    matches = subprocess.check_output([str(binary)], input=stream.getvalue(), text=True)
    return np.fromstring(matches, sep=" ").reshape(-1, 15)


def fit(head, optics, stars, binary, limit, verbose):
    guesses = hypotheses(binary, stars, head, optics, limit)
    if verbose:
        print(
            "triangle candidates",
            len(stars),
            len(head),
            limit,
            len(guesses),
            flush=True,
        )
    rotations = []
    for row in guesses:
        source = row[0:3].astype(int)
        target = row[3:6].astype(int)
        rays = row[6:].reshape(3, 3)
        guess = rotation(rays, stars[target])
        if any(np.linalg.norm(prev - guess) < 0.0001 for prev, _ in rotations):
            continue
        ids = np.flatnonzero(stars @ guess[2] > STOP - 1e-5)
        sensor = stars[ids] @ guess.T
        pred = project(sensor[:, :2], optics)
        delta = near((head - head[source[0]]) + project(rays[:1, :2], optics))
        diff = near(delta[None] - pred[:, None])
        i, j = np.where(np.linalg.norm(diff, axis=2) < 0.9)
        if len(i) < 7 or len(head) - len(i) not in (5, 6):
            continue
        if len(set(i)) != len(i) or len(set(j)) != len(i):
            continue
        assoc = stars[ids[i]]
        # The right-multiplied update is in camera coordinates. Centering
        # removes the nuisance translation without a separate fit.
        measured = pred[i] + diff[i, j]

        def residual(t, initial=guess, known=assoc, observations=measured):
            local = known @ initial.T @ Rotation.from_rotvec(t).as_matrix()
            error = project(local[:, :2], optics) - observations
            return (error - error.mean(0)).ravel()

        result = least_squares(residual, np.zeros(3), xtol=1e-13)
        rot = Rotation.from_rotvec(result.x).as_matrix().T @ guess
        if (assoc @ rot[2]).min() < STOP - 1e-7:
            continue
        if abs(result.fun).max() > 0.002:
            continue
        if verbose:
            print(
                "star support",
                len(i),
                "/",
                len(head),
                "maximum residual",
                abs(result.fun).max(),
                flush=True,
            )
        rotations.append((rot, len(i)))
    return rotations


def solve_groups(catalog, cal_groups, sky_groups, verbose=False):
    pilot, stars, binary, _ = catalog
    optics = [calibrate(pilot, z, verbose) for z in cal_groups]
    order = np.argsort([-len(g) for g in sky_groups])
    i, j = order
    for limit in [0.039, 0.053, 0.075]:
        found = []
        for a in range(2):
            found.extend(
                (a, rot, count)
                for rot, count in fit(
                    sky_groups[i], optics[a], stars, binary, limit, verbose
                )
            )
        if found:
            break
    (first,) = found
    a, R, n0 = first
    # Stars observed by the perpendicular head must be close to the
    # great circle normal to the first recovered boresight.
    band = stars[np.abs(stars @ R[2]) < 0.122]
    for limit in [0.042, 0.07, 0.11, 0.135]:
        second = fit(sky_groups[j], optics[1 - a], band, binary, limit, verbose)
        if second:
            break
    ((S, n1),) = second
    assert sorted([len(sky_groups[i]) - n0, len(sky_groups[j]) - n1]) == [5, 6]
    assert abs(R[2] @ S[2]) < 1e-5
    return R[2], S[2]


def poses(catalog, path, verbose=False):
    cal = path.with_name(path.name.replace("sky", "cal"))
    ca = groups(cal, verbose=verbose)
    sc = groups(path, verbose=verbose)
    return solve_groups(catalog, ca, sc, verbose)


def phase(catalog, path, lat, lon, verbose=False):
    a, b = poses(catalog, path, verbose)
    outward = np.cross(a, b)
    outward /= np.linalg.norm(outward)
    if np.sign(outward[2]) != np.sign(lat):
        outward *= -1
    ra = np.rad2deg(np.arctan2(outward[1], outward[0]))
    if verbose:
        print(
            "orthogonality error",
            np.rad2deg(np.arcsin(abs(a @ b))),
            "declination minus estimated latitude",
            np.rad2deg(np.arcsin(outward[2])) - lat,
        )
    return float((ra - lon) % 360)
