"""Untangle a folded optical star field without reading the source records."""

import ctypes
import io
import json
import subprocess
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory

import diffract
import equalizer
import numpy as np
import survey
from events import groups
from scipy.optimize import least_squares, linear_sum_assignment
from scipy.spatial.transform import Rotation


def index(root):
    tmp = TemporaryDirectory()
    binary = Path(tmp.name) / "match.so"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-shared",
            "-fPIC",
            str(Path(__file__).with_name("match.cpp")),
            "-o",
            str(binary),
        ],
        check=True,
    )
    lib = ctypes.CDLL(str(binary))
    lib.match.restype = ctypes.c_char_p
    lib.match.argtypes = (ctypes.c_char_p,)
    return (
        np.array(json.loads((root / "pilot.json").read_text())),
        survey.catalog(root / "sky.json", verbose=True),
        lib,
        tmp,
    )


N = 1080
F = 9180
BOUND = 1188
STOP = np.cos(np.deg2rad(7))


def near(x):
    return (x + N / 2) % N - N / 2


def project(pilot, optics):
    A, k, m, omega, b, c, coupling = optics
    x, y = pilot.T
    q = np.outer(x, omega)
    cross = y + x * x * (k + m * x) + np.sin(q) @ b + np.cos(q) @ c
    return (
        np.column_stack(
            (x + coupling * cross**2 + 0.028 * (np.floor(cross / 0.0105) % 2), cross)
        )
        @ A.T
    )


@lru_cache(maxsize=4)
def harmonics(key):
    pilot = np.array(key)
    x, y = pilot.T
    ids = np.array(list(combinations(range(7, 21), 4)))
    omega = ids * (2 * np.pi / 0.118)
    q = x[None, :, None] * omega[:, None]
    common = np.column_stack([y, x * x, x**3, np.ones(len(x))])
    design = np.concatenate(
        [np.broadcast_to(common, (len(ids),) + common.shape), np.sin(q), np.cos(q)],
        axis=2,
    )
    return omega, design, np.linalg.pinv(design)


def fit_optics(pilot, points, routed, verbose):
    # The final three nonconstant terms encode the symmetric outer
    # product of the second inverse row. Its second component is positive.
    # Recover sqrt(lambda) times each relative V from that outer product.
    dx = points / F
    r, t = dx.T
    mat = np.column_stack([r, t, -r * r, -2 * r * t, -t * t, np.ones(len(r))])
    inverse = np.linalg.pinv(mat)
    _, _, _, b, c, _ = inverse @ routed
    assert 0.8 < c < 2.8 and abs(b) < 0.43
    # The error in the inferred scaled V displacements is bounded from
    # the pseudoinverse of all lifted pilot rows, including a free offset.
    db, dc = 1e-8 * np.sum(abs(inverse[3:5]), axis=1)
    assert db < 0.001 and dc < 0.001
    uncertainty = np.linalg.norm(
        1.13 * abs(r) * db + (0.32 * abs(r) + 0.57 * abs(t)) * dc + 1e-8
    )
    v = np.sqrt(c) * t + b / np.sqrt(c) * r
    omega, design, inverse = harmonics(tuple(map(tuple, pilot)))
    fit = inverse @ v
    errors = abs((design @ fit[:, :, None])[:, :, 0] - v).max(1)
    valid = np.flatnonzero(errors <= uncertainty)
    if len(valid) != 1:
        raise ValueError("No unique harmonic support")
    i = valid[0]
    root = fit[i, 0]
    g = fit[i] / root
    k, m = g[1:3]
    theta = omega[i]
    start = (np.eye(2), k, m, theta, g[4:8], g[8:], root**2)
    plane = project(pilot, start)
    coef = np.linalg.lstsq(
        np.column_stack([plane, np.ones(len(plane))]), points, rcond=None
    )[0]
    params = np.r_[coef[:2].T.ravel(), k, m, g[4:], root**2, coef[2]]

    def optics(z):
        return z[:4].reshape(2, 2), z[4], z[5], theta, z[6:10], z[10:14], z[14]

    def fun(z):
        return (project(pilot, optics(z)) + z[15:] - points).ravel()

    result = least_squares(fun, params, x_scale="jac")
    A, k, m, _, b, c, coupling = optics(result.x)
    r = np.hypot(b, c)
    if (
        abs(result.fun).max() > 0.002
        or abs(A - F * np.eye(2)).max() > BOUND + 1
        or abs(k - 1.5) > 0.451
        or abs(m) > 8.01
        or not 1.099 < coupling < 1.951
        or r.min() < 0.000779
        or r.max() > 0.001381
    ):
        raise ValueError("Scan outside operating range")
    if verbose:
        runner = np.partition(errors, 1)[1]
        print(
            "pilot support",
            len(points),
            "orders",
            np.rint(theta * 0.118 / (2 * np.pi)).astype(int),
            "peak residual",
            abs(result.fun).max(),
            "next support",
            runner,
            "bound",
            uncertainty,
        )
    return optics(result.x)


def calibrate(pilot, positions, verbose=False):
    x, y = pilot.T
    v = y + 1.5 * x * x
    u = x + 1.525 * v * v
    base = np.column_stack((u, v))
    Dv = 0.45 * x * x + 8 * abs(x) ** 3 + 4 * 0.00138
    Du = 0.425 * v**2 + 1.95 * Dv * (2 * abs(v) + Dv)
    error = np.column_stack([Du, Dv])
    delta = base[None] - base[:, None]
    both = error[None] + error[:, None]
    span = F * both + BOUND * (abs(delta) + both).sum(2, keepdims=True) + 0.001
    # Choose five offset rays with high nominal polynomial volume and
    # inexpensive searches over possible integer lifts.
    combinations6 = np.array(list(combinations(range(len(pilot)), 6)))
    u, v = base.T
    X = np.column_stack([u, v, u**2, 2 * u * v, v**2, np.ones(len(x))])
    volume = abs(np.linalg.det(X[combinations6]))
    weight = np.maximum(0.03, np.prod(2 * span / N, axis=-1))
    trials = weight[combinations6[:, :, None], combinations6[:, None, :]].prod(2)
    idx = np.argmax(volume / trials.min(1) ** 0.75)
    group = combinations6[idx]
    anchor = group[trials[idx].argmin()]
    edges = group[group != anchor]
    ranges = span[anchor]
    assert ranges.max() + BOUND * 0.028 < N / 2
    left = np.flatnonzero(np.arange(len(x)) != anchor)
    # The two ray paths shift the prediction differently. The half-period
    # bound means at most one representative per route and observed point.
    routes = np.array([0.0, 0.028])
    models = []
    for origin_route in routes:
        shifts = routes - origin_route
        expect = F * (
            delta[anchor, :, None, :] + np.column_stack([shifts, np.zeros(2)])
        )
        size = span[anchor, :, None, :] + BOUND * abs(shifts)[None, :, None]
        for j, origin in enumerate(positions):
            offset = near(positions[None, None] - origin - expect[:, :, None])
            row, which, col = np.where((abs(offset) < size[:, :, None]).all(-1))
            keep = (col != j) & (row != anchor)
            row, which, col = row[keep], which[keep], col[keep]
            vals = (offset[row, which, col] + expect[row, which]) / F
            targets = x[row] - x[anchor] + shifts[which]
            a, b = vals.T
            terms = np.column_stack((a, b, -a * a, -2 * a * b, -b * b))
            per = [np.flatnonzero(row == p) for p in range(len(x))]
            if any(not len(per[k]) for k in left):
                continue
            idx = np.stack(
                np.meshgrid(*(per[k] for k in edges), indexing="ij"), axis=-1
            ).reshape(-1, 5)
            distinct = (np.diff(np.sort(col[idx], axis=1), axis=1) > 0).all(1)
            idx = idx[distinct]
            mat = terms[idx]
            if not len(idx):
                continue
            # Each row of the inverse gives exact interpolation weights.
            # Bound the amplification of measurement errors for every tuple.
            inv = np.linalg.inv(mat)
            solved = np.einsum("ijk,ik->ij", inv, targets[idx])
            eta = 1.0e-8
            margin = np.sum(abs(inv), axis=2) * eta
            # c, h as in the algebraic inverse. Keep the full physical box.
            lower = np.array([0.735, -0.96, 0, -0.42, 0.81])
            upper = np.array([1.31, 0.96, 0.061, 0.42, 2.72])
            accept = np.all(
                (solved + margin >= lower) & (solved - margin <= upper), axis=1
            )
            # Every remaining ray must have a match within its own propagated
            # error budget. Then enforce the complete one-to-one assignment.
            for pos in np.flatnonzero(accept):
                w = solved[pos]
                possible = abs(terms @ w - targets) <= eta * (
                    1 + np.sum(abs(terms @ inv[pos]), axis=1)
                )
                candidates = [v[possible[v]] for v in (per[k] for k in left)]
                if not all(len(v) > 0 for v in candidates):
                    continue
                for assignment in product(*candidates):
                    if len(set(col[list(assignment)])) != len(left):
                        continue
                    points = np.zeros_like(pilot)
                    points[left] = F * vals[list(assignment)]
                    routed = x + origin_route
                    routed[left] += shifts[which[list(assignment)]]
                    models.append((points, routed))
    if len(models) != 1:
        raise ValueError(f"Expected a single calibration, got {len(models)}")
    points, routed = models[0]
    return fit_optics(pilot, points, routed, verbose)


def rotation(x, y):
    u, _, vt = np.linalg.svd(x.T @ y)
    return u @ np.diag([1, 1, np.linalg.det(u @ vt)]) @ vt


def hypotheses(binary, stars, spots, optics, limit):
    A, k, m, omega, b, c, coupling = optics
    inv = np.linalg.inv(A.T)
    stream = io.StringIO()
    print(len(stars), len(spots), limit, k, m, coupling, file=stream)
    np.savetxt(stream, np.column_stack((omega, b, c)), fmt="%.15g")
    np.savetxt(stream, stars, fmt="%.15g")
    np.savetxt(stream, np.vstack([near(spots), N * np.eye(2)]) @ inv, fmt="%.15g")
    matches = binary.match(stream.getvalue().encode())
    if matches is None:
        raise ValueError("Malformed triangle query")
    return np.fromstring(matches.decode(), sep=" ").reshape(-1, 15)


def assignments(diff):
    # All remaining events must be associated one to one with distinct stars.
    cost = np.sum(diff * diff, axis=2)
    if cost.shape[0] < cost.shape[1] or np.max(cost.min(axis=0)) > 16:
        return
    try:
        yield linear_sum_assignment(np.where(cost < 16, cost, np.inf))
    except ValueError:
        return


def fit(head, optics, stars, binary, limit, verbose):
    guesses = hypotheses(binary, stars, head.reshape(-1, 2), optics, limit)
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
        base = head.reshape(-1, 2)[source[0]]
        delta = near((head - base) + project(rays[:1, :2], optics))
        options = near(delta[None] - pred[:, None, None])
        # Minimize over both aliases inside each assignment cost.
        nearest = (options**2).sum(-1).argmin(axis=2)
        diff = np.take_along_axis(options, nearest[:, :, None, None], axis=2)[:, :, 0]
        for i, j in assignments(diff):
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
            if abs(result.fun).max() > 0.08:
                continue
            if any(np.linalg.norm(prev - rot) < 1e-5 for prev, _ in rotations):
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
            break
    return rotations


def solve_groups(catalog, cal_groups, sky_groups, verbose=False):
    pilot, stars, binary, _ = catalog
    cal_groups, sky_groups = equalizer.unlock(cal_groups, sky_groups)
    optics = [calibrate(pilot, z, verbose) for z in cal_groups]
    clean = diffract.correct_pair(sky_groups, verbose)
    assert sorted(len(g) - len(z) for g, z in zip(sky_groups, clean)) == [5, 6]
    sky_groups = clean
    order = np.argsort([-len(g) for g in sky_groups])
    for limit in [0.026, 0.033, 0.039, 0.05]:
        found = []
        for i in order:
            j = 1 - i
            for a in range(2):
                found.extend(
                    (a, rot, count)
                    for rot, count in fit(
                        sky_groups[i], optics[a], stars, binary, limit, verbose
                    )
                )
            if found:
                break
        if found:
            break
    (first,) = found
    a, R, n0 = first
    # Stars observed by the perpendicular head must be close to the
    # great circle normal to the first recovered boresight.
    band = stars[np.abs(stars @ R[2]) < 0.122]
    for limit in [0.035, 0.052, 0.072, 0.102, 0.125]:
        second = fit(sky_groups[j], optics[1 - a], band, binary, limit, verbose)
        if second:
            break
    ((S, n1),) = second
    assert len(sky_groups[i]) == n0 and len(sky_groups[j]) == n1
    assert abs(R[2] @ S[2]) < 1e-4
    return R, S


def orientations(catalog, path, verbose=False):
    cal = path.with_name(path.name.replace("sky", "cal"))
    ca = groups(cal, verbose=verbose)
    sc = groups(path, verbose=verbose)
    return solve_groups(catalog, ca, sc, verbose)


def poses(catalog, path, verbose=False):
    a, b = orientations(catalog, path, verbose)
    return a[2], b[2]


def twist(a, b, n):
    """Roll of the second head's X axis after parallel transport into the first."""
    beta_a = np.arctan2(n @ a[1], n @ a[0])
    beta_b = np.arctan2(n @ b[1], n @ b[0])
    return float(np.degrees(beta_a - beta_b) % 360)


def phase(catalog, path, lat, lon, verbose=False):
    a, b = orientations(catalog, path, verbose)
    outward = np.cross(a[2], b[2])
    outward /= np.linalg.norm(outward)
    if np.sign(outward[2]) != np.sign(lat):
        a, b = b, a
        outward *= -1
    if verbose:
        print(
            "orthogonality error",
            np.rad2deg(np.arcsin(abs(a[2] @ b[2]))),
            "declination minus estimated latitude",
            np.rad2deg(np.arcsin(outward[2])) - lat,
        )
    return twist(a, b, outward)
