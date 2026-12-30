"""Untangle a folded optical star field without reading the source records."""
from itertools import combinations
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import cv2
import io
import numpy as np
from scipy import ndimage
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

N = 1080
F = 34000.0
STOP = np.tan(np.deg2rad(7))


def wrap(x):
    return (x + N/2) % N - N/2


def array(path):
    return cv2.imread(str(path), 0).astype(float) - 2


def extract(image, ref):
    # Each peak is a source, not an individual diffraction lobe.
    score = np.fft.irfft2(np.fft.rfft2(image) * np.fft.rfft2(ref).conj())
    peaks = (score > .32 * score.max()) & (score == ndimage.maximum_filter(score, 7, mode="wrap"))
    centers = np.argwhere(peaks)[:, ::-1]
    lobes = np.argwhere((ref > 150) & (ref == ndimage.maximum_filter(ref, 5)))[:, ::-1]
    yy, xx = np.mgrid[-4:5, -4:5]
    u, v = np.moveaxis(centers[:, None] + lobes[None], -1, 0)
    patches = image[(v[..., None]+yy.ravel()) % N, (u[..., None]+xx.ravel()) % N]
    # Trim locally contaminated replicas. Refine each subpixel phase by fitting a Gaussian.
    patch = np.sort(patches, axis=1)[:, 4:-5].mean(axis=1)
    off = np.zeros_like(centers, dtype=float)
    xy = np.stack([xx, yy], -1).reshape(1, -1, 2)
    for _ in range(6):
        delta = xy - off[:, None]
        model = np.exp(-np.sum(delta*delta, axis=-1)/(2*1.45**2))
        amp = np.sum(patch*model, axis=1)/np.sum(model**2, axis=1)
        derivative = model[..., None]*delta/(1.45**2)
        error = patch/amp[:, None]-model
        off += np.einsum('nij,nj->ni', np.linalg.pinv(derivative), error)
    return wrap(centers + off) * [1, -1]


def project(p, q):
    A = p[:4].reshape(2, 2)
    return p[4:6] + (q @ A.T)*(1 + p[6]*np.sum(q*q, axis=1, keepdims=True))


def calibrate(q, spots, verbose=False):
    # Anchor the low-distortion region with three-point affine hypotheses.
    inner = q[np.linalg.norm(q, axis=1) < .040]
    design = np.column_stack([inner, np.ones(len(inner))])
    diff = wrap(spots - F*inner[:, None])
    candidates = np.linalg.norm(diff, axis=2).argsort(axis=1)[:, :2]
    triples = np.array(list(combinations(range(len(inner)), 3)))
    m = design[triples]
    stable = np.abs(np.linalg.det(m)) > .0002
    inv = np.linalg.inv(m[stable])
    trials = []
    for k in range(8):
        sel = candidates[:, (k >> np.arange(3)) & 1]
        change = diff[triples[stable], sel[triples[stable], np.arange(3)]]
        solutions = inv @ change
        valid = ((abs(solutions[:, :2]) < 820).all(axis=(1, 2))
                 & (abs(solutions[:, 2]) < 45).all(axis=1))
        trials.append(solutions[valid])
    trials = np.vstack(trials)
    pred = design @ trials
    d = np.linalg.norm(diff[None] - pred[:, :, None], axis=3).min(axis=2)
    guess = trials[np.argmin(np.median(d, axis=1))]
    params = np.r_[(F*np.eye(2) + guess[:2].T).ravel(), guess[2], 0.]
    # Expand the trusted radius as the radial term comes into focus.
    for cutoff in [.043, .060, .080, .100, .126, .126]:
        pred = project(params, q)
        delta = wrap(spots - pred[:, None])
        idx = np.linalg.norm(delta, axis=2).argmin(axis=1)
        observed = pred + delta[np.arange(len(q)), idx]
        use = np.linalg.norm(q, axis=1) < cutoff
        params = least_squares(lambda p: (project(p, q[use])-observed[use]).ravel(),
                               params, loss="soft_l1", f_scale=1, x_scale="jac").x
    miss = np.linalg.norm(project(params, q) - observed, axis=1)
    if verbose:
        print("pilot matches", len(set(idx)), "of", len(q), "maximum residual", max(miss))
    assert len(set(idx)) == len(q) and max(miss) < .08
    return params


def lift(p, spots):
    offsets = np.mgrid[-5:6, -5:6].reshape(2, -1).T
    g = (spots[:, None] + N*offsets - p[4:6]) @ np.linalg.inv(p[:4].reshape(2, 2)).T
    q = g
    for _ in range(12):
        q = g / (1 + p[6]*np.sum(q*q, axis=-1, keepdims=True))
    ids, cells = np.where(np.linalg.norm(q, axis=-1) <= STOP + 1e-6)
    v = np.column_stack([q[ids, cells], np.ones(len(ids))])
    return v/np.linalg.norm(v, axis=1, keepdims=True), ids


def index(root):
    tmp = TemporaryDirectory()
    binary = Path(tmp.name)/"match"
    subprocess.run(["c++", "-std=c++17", "-O3", str(Path(__file__).with_name("match.cpp")),
                    "-o", str(binary)], check=True)
    return (array(root / 'kernel.png'), np.array(json.loads((root / "pilot.json").read_text())),
            np.array(json.loads((root / "sky.json").read_text())), binary, tmp)


def poses(catalog, path, verbose=False):
    kernel, pilot, stars, binary, _ = catalog
    cal = path.with_name(path.name.replace("sky", "cal"))
    p = calibrate(pilot, extract(array(cal), kernel), verbose)
    beams = extract(array(path), kernel)
    rays, ids = lift(p, beams)
    stream = io.StringIO()
    print(len(stars), len(rays), file=stream)
    np.savetxt(stream, stars, fmt="%.13f")
    np.savetxt(stream, np.column_stack([rays, ids]), fmt=["%.13f"]*3+["%d"])
    matches = subprocess.check_output([str(binary)], input=stream.getvalue(), text=True)
    triangles = np.fromstring(matches, dtype=int, sep=" ").reshape(-1, 6)
    tree = cKDTree(stars)
    candidates = []

    def rotation(x, y):
        u, _, vt = np.linalg.svd(x.T @ y)
        return u @ np.diag([1, 1, np.linalg.det(u @ vt)]) @ vt

    for t in triangles:
        rot = rotation(rays[t[:3]], stars[t[3:]])
        if np.max(abs(rays[t[:3]] @ rot - stars[t[3:]])) > 2e-6:
            continue
        if any(np.linalg.norm(m - rot) < .0004 for n, m in candidates if n >= 6):
            continue
        for tol in [1e-5, 1.5e-6]:
            d, indices = tree.query(rays @ rot, distance_upper_bound=tol)
            valid = d < tol
            if valid.sum() < 3:
                break
            rot = rotation(rays[valid], stars[indices[valid]])
        support = min(len(set(indices[valid])), len(set(ids[valid])))
        candidates.append((support, rot))
    candidates.sort(key=lambda e: -e[0])
    if verbose:
        print(path.name, len(beams), "sources,", len(rays), "possible rays,",
              len(triangles), "triangles, pose votes", [n for n, _ in candidates[:8]], flush=True)
    assert len(candidates) >= 2 and candidates[1][0] >= 6
    assert len(candidates) == 2 or candidates[2][0] < 6
    return [m[2] for n, m in candidates[:2]]


def phase(catalog, path, lat, lon, verbose=False):
    a, b = poses(catalog, path, verbose)
    outward = np.cross(a, b)
    outward /= np.linalg.norm(outward)
    if np.sign(outward[2]) != np.sign(lat):
        outward *= -1
    ra = np.rad2deg(np.arctan2(outward[1], outward[0]))
    if verbose:
        print("orthogonality error", np.rad2deg(np.arcsin(abs(a @ b))),
              "declination minus estimated latitude", np.rad2deg(np.arcsin(outward[2])) - lat)
    return float((ra - lon) % 360)
